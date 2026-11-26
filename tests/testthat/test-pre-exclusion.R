load_test_downstream_functions(c("01_ReadData","02_DataClean"), envir = environment())

testthat::test_that("SoupX uses the current filtered GEX cells without enlarging the baseline", {
  counts <- matrix(1:8, nrow = 2, dimnames = list(c("gene1", "gene2"), c("A", "extra", "B", "C")))
  aligned <- suppressMessages(align_soupx_gex_cells(counts, c("B", "A", "C"), "EG-4"))
  testthat::expect_identical(colnames(aligned), c("B", "A", "C"))
  testthat::expect_identical(aligned, counts[, c("B", "A", "C")])
  testthat::expect_error(align_soupx_gex_cells(counts, c("A", "missing"), "EG-4"), "force_soupx = TRUE")
  colnames(counts)[2] <- "A"
  testthat::expect_error(align_soupx_gex_cells(counts, "A", "EG-4"), "invalid cell barcodes")
})

testthat::test_that("baseline and SoupX read the same filtered barcode file", {
  directory <- tempfile("gex-")
  dir.create(directory)
  writeLines(c("B", "A"), file.path(directory, "barcodes.tsv"))
  testthat::expect_identical(read_filtered_gex_barcodes(directory), c("B", "A"))
  connection <- gzfile(file.path(directory, "barcodes.tsv.gz"), "wt")
  writeLines(c("C", "A"), connection)
  close(connection)
  testthat::expect_identical(read_filtered_gex_barcodes(directory), c("C", "A"))
  connection <- gzfile(file.path(directory, "barcodes.tsv.gz"), "wt")
  writeLines(c("A", "A"), connection)
  close(connection)
  testthat::expect_error(read_filtered_gex_barcodes(directory), "unique")
})

testthat::test_that("step 2 recovers the reported five-sample cached superset by barcode", {
  baseline <- data.frame(sample_id = c("EG-4", "naive-4", "ZTN-Vd2", "Pan-2", "pan-3"),
    sample_name = c("MSH2_4", "Unexpanded_4", "PAN_1", "PAN_2", "PAN_3"),
    original_cells = c(6019, 11267, 9119, 5577, 9368))
  extra_counts <- c(22, 5, 25, 4, 36)
  expected <- setNames(lapply(baseline$original_cells, function(n) paste0("bc", seq_len(n))), baseline$sample_id)
  metadata <- do.call(rbind, lapply(seq_len(nrow(baseline)), function(i) {
    id <- baseline$sample_id[i]
    barcodes <- c(expected[[id]], paste0("extra", seq_len(extra_counts[i])))
    data.frame(orig.ident = rep(id, length(barcodes)), row.names = paste0(id, "_", barcodes))
  }))
  reader <- function(path) expected[[basename(dirname(dirname(path)))]]
  result <- plan_step2_gex_alignment(metadata, baseline, "unused", read_barcodes = reader)
  testthat::expect_true(result$repaired)
  testthat::expect_equal(result$samples$extra_checkpoint_cells, extra_counts)
  testthat::expect_equal(result$samples$aligned_cells, baseline$original_cells)
  testthat::expect_equal(nrow(result$removed), 92)
  testthat::expect_equal(length(result$cells), sum(baseline$original_cells))
  testthat::expect_false(any(result$removed$barcode %in% result$cells))
  testthat::expect_equal(nrow(metadata), sum(baseline$original_cells) + 92)
})

testthat::test_that("step 2 rejects unverifiable alignment rather than changing the denominator", {
  baseline <- data.frame(sample_id = "A", sample_name = "AB3_1", original_cells = 2)
  metadata <- data.frame(orig.ident = rep("A", 3), row.names = c("A_a", "A_b", "A_extra"))
  testthat::expect_error(plan_step2_gex_alignment(metadata, baseline, "unused",
    read_barcodes = function(...) c("a", "b", "c")), "differs from the recorded baseline")
  testthat::expect_error(plan_step2_gex_alignment(metadata, baseline, "unused",
    read_barcodes = function(...) c("a", "missing")), "lacks 1 current filtered GEX")
  result <- plan_step2_gex_alignment(metadata[1:2, , drop = FALSE], baseline, "unused",
    read_barcodes = function(...) stop("Should not read Cell Ranger inputs for an unchanged checkpoint"))
  testthat::expect_false(result$repaired)
  testthat::expect_identical(result$cells, c("A_a", "A_b"))
})

testthat::test_that("step 1 cannot replace changed baseline counts while retaining old RDS files", {
  baseline <- data.frame(sample_id = "A", pre_exclusion_gex_cells = 10L, post_sample_exclusion_gex_cells = 10L)
  csv <- tempfile(fileext = ".csv")
  rds <- tempfile(fileext = ".rds")
  write.csv(baseline, csv, row.names = FALSE)
  saveRDS(1, rds)
  changed <- transform(baseline, pre_exclusion_gex_cells = 5L, post_sample_exclusion_gex_cells = 5L)
  testthat::expect_error(check_step1_baseline_replacement(changed, csv, rds), "Refusing to replace")
  testthat::expect_equal(read.csv(csv)$pre_exclusion_gex_cells, 10L)
  testthat::expect_true(check_step1_baseline_replacement(changed, csv, rds, rebuild = TRUE))
  testthat::expect_true(check_step1_baseline_replacement(baseline, csv, rds))
})

testthat::test_that("excluded samples retain original counts and matched-cell recovery", {
  annotation <- data.frame(
    barcode = c("Blank-2_A", "Blank-2_A", "Blank-2_B", "Blank-2_C", "Blank-2_outside"),
    chain = c("TRD", "TRD", "TRG", "TRG", "TRD"),
    productive = c("TRUE", "true", "true", "false", "true"),
    is_cell = c(TRUE, TRUE, TRUE, TRUE, FALSE)
  )
  result <- summarise_pre_exclusion_sample(annotation, c("A", "B", "C"),
    "Blank-2", "Blank_2", "Blank", TRUE, "Configured low-cell-count exclusion")
  testthat::expect_identical(result$samples$sample_name, "Blank_2")
  testthat::expect_equal(result$samples$pre_exclusion_gex_cells, 3)
  testthat::expect_equal(result$samples$post_sample_exclusion_gex_cells, 0)
  testthat::expect_equal(result$samples$cells_removed_by_sample_exclusion, 3)
  testthat::expect_equal(result$samples$percent_removed_by_sample_exclusion, 100)
  testthat::expect_equal(result$samples$total_contigs, 5)
  testthat::expect_equal(result$samples$gex_cells_with_productive_TRD, 1)
  testthat::expect_equal(result$samples$gex_cells_with_productive_TRG, 1)
  testthat::expect_equal(result$samples$gex_cells_with_productive_both, 0)
  testthat::expect_equal(sum(result$contigs$contigs), 5)
  testthat::expect_equal(sum(result$contigs$contigs_in_gex_cells), 4)
  testthat::expect_true(all(result$contigs$excluded))
})

testthat::test_that("zero contigs and zero GEX cells have defined counts and undefined rates", {
  annotation <- data.frame(barcode = character(), chain = character(), productive = character())
  result <- summarise_pre_exclusion_sample(annotation, character(),
    "empty", "Empty_1", "Blank", FALSE, "")
  testthat::expect_equal(result$samples$total_contigs, 0)
  testthat::expect_equal(result$samples$pre_exclusion_gex_cells, 0)
  testthat::expect_true(is.na(result$samples$percent_gex_cells_with_productive_TRD))
  testthat::expect_equal(nrow(result$contigs), 0)
})

testthat::test_that("recovery includes all GEX cells and deduplicates productive barcodes", {
  annotation <- data.frame(barcode = c("A", "A", "A", "B", "B", "C", "D", "outside"),
    chain = c("TRD", "TRD", "TRG", "TRG", "TRD", "TRA", "TRD", "TRD"),
    productive = c("true", "TRUE", "true", "true", "false", "1", "false", "true"))
  metadata <- data.frame(barcode = c("A", "B", "C", "D", "E", "F"),
    sample_name = c(rep("Sample_1", 5), "Sample_2"), group = "AB3")
  result <- summarise_productive_recovery(annotation, metadata)
  testthat::expect_equal(result$gex_cells, c(5, 1))
  testthat::expect_equal(result$productive_cells, c(3, 0))
  testthat::expect_equal(result$percent_productive_cells, c(60, 0))
  testthat::expect_equal(result$percent_productive_contigs[1], 500/7)
  testthat::expect_equal(result$cells_with_TRD, c(1, 0))
  testthat::expect_equal(result$cells_with_TRG, c(2, 0))
  testthat::expect_equal(result$cells_with_either, c(2, 0))
  testthat::expect_equal(result$cells_with_both, c(1, 0))
  testthat::expect_equal(result$recovery_denominator_cells, c(5, 1))
  testthat::expect_true(all(result$recovery_denominator == "All included GEX cells before receptor filtering"))
  testthat::expect_equal(result$percent_TRD[1], 20)
  testthat::expect_equal(result$percent_TRG[1], 40)
  testthat::expect_equal(result$percent_either[1], 40)
  testthat::expect_equal(result$percent_both[1], 20)
  testthat::expect_true(all(result[2, c("percent_TRD", "percent_TRG", "percent_either", "percent_both")] == 0))
  testthat::expect_equal(nrow(metadata), 6)
})
