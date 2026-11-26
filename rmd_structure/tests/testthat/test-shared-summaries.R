testthat::test_that("migrated filtering statistics retain the original denominator and excluded samples", {
  parameters <- test_parameters(2)
  scope <- new_step_scope(make_context(architecture_root, 2, parameters), parameters)
  before <- data.frame(orig.ident = rep("A", 4), sample_name = rep("AB3_1", 4))
  baseline <- data.frame(sample_id = c("A", "Blank-2"), sample_name = c("AB3_1", "Blank_2"), original_cells = c(10, 3))
  result <- scope$filter_stats_by_sample(before, before[1:2, ], "chain_limit", "trd <= 2 & trg <= 2",
    stage_order = 4L, numerical_thresholds = c(trd_lte = 2, trg_lte = 2), original_sample_counts = baseline)
  testthat::expect_equal(result$original_cells, c(10, 3))
  testthat::expect_equal(result$cumulative_retention_percent, c(20, 0))
  testthat::expect_equal(result$percent_removed_from_stage_input[1], 50)
  testthat::expect_true(is.na(result$percent_removed_from_stage_input[2]))
  testthat::expect_equal(result$threshold_trd_lte, c(2, 2))
  testthat::expect_equal(result$before_cells - result$after_cells, result$filtered_cells)
})

testthat::test_that("migrated pre-exclusion summaries keep Blank-2 and do not inflate cell recovery", {
  parameters <- test_parameters(1)
  scope <- new_step_scope(make_context(architecture_root, 1, parameters), parameters)
  annotation <- data.frame(barcode = c("Blank-2_A", "Blank-2_A", "Blank-2_B"),
    chain = c("TRD", "TRD", "TRG"), productive = c(TRUE, TRUE, TRUE))
  result <- scope$summarise_pre_exclusion_sample(annotation, c("A", "B", "C"),
    "Blank-2", "Blank_2", "Blank", TRUE, "Configured sample exclusion")
  testthat::expect_equal(result$samples$pre_exclusion_gex_cells, 3)
  testthat::expect_equal(result$samples$gex_cells_with_productive_TRD, 1)
  testthat::expect_equal(result$samples$gex_cells_with_productive_TRG, 1)
  testthat::expect_equal(result$samples$post_sample_exclusion_gex_cells, 0)
  testthat::expect_equal(sum(result$contigs$contigs), 3)
  testthat::expect_equal(result$samples$gex_cells_with_any_productive_contig, 2)
  testthat::expect_equal(result$samples$percent_productive_cells_with_TRD, 50)
  testthat::expect_equal(result$samples$percent_productive_cells_with_either, 100)
  metadata <- data.frame(barcode = c("Blank-2_A", "Blank-2_B", "Blank-2_C"),
    sample_name = "Blank_2", group = "Blank")
  recovery <- scope$summarise_productive_recovery(annotation, metadata)
  testthat::expect_equal(recovery$productive_cells, 2)
  testthat::expect_equal(recovery$recovery_denominator_cells, 3)
  testthat::expect_equal(recovery$percent_TRD, 100/3)
  testthat::expect_equal(recovery$percent_TRG, 100/3)
  testthat::expect_equal(recovery$percent_either, 200/3)
  testthat::expect_equal(recovery$percent_both, 0)
})

testthat::test_that("migrated doublet diagnostics score chain-excluded cells", {
  parameters <- test_parameters(2)
  scope <- new_step_scope(make_context(architecture_root, 2, parameters), parameters)
  metadata <- data.frame(orig.ident = rep("A", 4), sample_name = "AB3_1",
    trd = 0:3, trg = c(0, 1, 1, 2), scDblFinder.score = c(0, .1, .2, .9),
    scDblFinder.class = c("singlet", "singlet", "singlet", "doublet"))
  audit <- scope$make_doublet_receptor_audit(metadata)
  summaries <- scope$summarise_doublet_receptor_audit(audit)
  testthat::expect_equal(nrow(audit), 4)
  testthat::expect_equal(summaries$samples$percent_predicted_doublets, 25)
  testthat::expect_equal(summaries$samples$percent_receptor_filter_removed, 50)
  testthat::expect_equal(summaries$samples$rho_TRD_vs_doublet_score, 1)
  testthat::expect_equal(sum(summaries$combinations$cells), 4)
})

testthat::test_that("rebuilding step 1 reuses SoupX and selects current sample barcodes", {
  parameters <- test_parameters(1)
  parameters$force_read_data <- TRUE
  parameters$force_soupx <- FALSE
  scope <- test_step_helpers(1, parameters)
  directory <- tempfile("soupx-cache-")
  dir.create(directory)
  filtered <- file.path(directory, "filtered")
  dir.create(filtered)
  writeLines(c("B", "A"), file.path(filtered, "barcodes.tsv"))
  counts <- Matrix::Matrix(matrix(1:6, nrow = 2), sparse = TRUE)
  prefix <- file.path(directory, "EG-4_soupx_adjusted_counts")
  invisible(Matrix::writeMM(counts, paste0(prefix, ".mtx")))
  write.csv(data.frame(gene = c("gene1", "gene2")), paste0(prefix, "_genes.csv"), row.names = FALSE)
  write.csv(data.frame(barcode = c("A", "extra", "B")), paste0(prefix, "_barcodes.csv"), row.names = FALSE)
  write.csv(data.frame(rho = rep(.1, 3), nUMIs = rep(10, 3), row.names = c("A", "extra", "B")),
    file.path(directory, "EG-4_soupx_metadata.csv"))
  scope$readMM <- Matrix::readMM
  scope$make_soupx_plots <- function(...) invisible(NULL)
  # A nonexistent raw path proves that ambient correction is not rerun.
  result <- suppressMessages(scope$run_soupx("EG-4", "does-not-exist", filtered, directory))
  testthat::expect_identical(colnames(result$adjusted_counts), c("B", "A"))
  testthat::expect_equal(unname(as.matrix(result$adjusted_counts)), matrix(c(5, 6, 1, 2), nrow = 2))
  testthat::expect_null(result$soup_channel)
})
