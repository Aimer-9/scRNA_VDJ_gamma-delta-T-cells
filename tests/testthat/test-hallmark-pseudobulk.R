load_test_downstream_functions(NULL, envir = environment())

testthat::test_that("Hallmark summaries preserve sample means despite unequal sample cell counts", {
  scores <- rbind(HALLMARK_A = c(1, 1, 1, 0, .5), HALLMARK_B = c(0, 0, 0, 1, .5))
  colnames(scores) <- paste0("c", 1:5)
  metadata <- data.frame(sample_name = c("A", "A", "A", "B", "B"), group = "MSH2",
    cell_type = c("Vd1", "Vd1", "Vd1", "Vd1", "Vd2"), row.names = colnames(scores))
  result <- aggregate_hallmark_by_sample(scores, metadata, "cell_type", min_cells = 1)
  a <- which(result$columns$sample_name == "A" & result$columns$population == "Vd1")
  b <- which(result$columns$sample_name == "B" & result$columns$population == "Vd1")
  testthat::expect_equal(result$means["HALLMARK_A", a], 1)
  testthat::expect_equal(result$means["HALLMARK_A", b], 0)
  testthat::expect_equal(mean(result$means["HALLMARK_A", c(a, b)]), .5)
  testthat::expect_equal(result$columns$n_cells[a], 3)
  testthat::expect_equal(ncol(result$means), 3) # Absent A/Vd2 is not a zero column.
  testthat::expect_true(all(is.finite(result$zscore)))
  sparse <- aggregate_hallmark_by_sample(scores, metadata, "cell_type", min_cells = 2)
  testthat::expect_equal(sum(sparse$columns$included), 1)
  testthat::expect_equal(ncol(sparse$means), 3) # Small aggregates stay in the audit.
  testthat::expect_equal(as.vector(sparse$zscore), c(0, 0))
})

testthat::test_that("clone membership and additional controls retain original populations", {
  scores <- matrix(c(.1, .2, .9), nrow = 1,
    dimnames = list("HALLMARK_A", c("a", "b", "c")))
  metadata <- data.frame(sample_name = "MSH2_3", group = "MSH2",
    cell_type = c("Naive Vd1", "Effector Vd1", "Effector Vd1"),
    clone = c("R1", "R1", "R2"), row.names = colnames(scores))
  result <- aggregate_hallmark_by_sample(scores, metadata, c("cell_type", "clone"), 1,
    extra_populations = list(`MSH2_3 non-marker` = c("a", "b")))
  extra <- which(result$columns$population == "MSH2_3 non-marker")
  testthat::expect_equal(result$columns$n_cells[extra], 2)
  testthat::expect_equal(unname(result$means[, extra]), .15)
  testthat::expect_equal(nrow(result$columns), 4)
  testthat::expect_true("Naive Vd1 | R1" %in% result$columns$population)
  testthat::expect_identical(metadata$cell_type, c("Naive Vd1", "Effector Vd1", "Effector Vd1"))
})

testthat::test_that("MSH2 same-sample negative membership requires productive TRD and ignores state labels", {
  metadata <- data.frame(barcode = letters[1:7], sample_name = c(rep("MSH2_3", 6), "MSH2_4"),
    cell_type = c("Pre-activated Vd1", "Naive Vd1", "Effector Vd1", "Naive Vd1", "Naive Vd1", "Effector Vd2", "Naive Vd1"),
    row.names = letters[1:7])
  annotation <- data.frame(barcode = c("a", "b", "c", "d", "e", "f", "g"),
    chain = c("TRD", "TRD", "TRD", "TRG", "TRD", "TRD", "TRD"),
    productive = c(TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, TRUE),
    cdr3 = c("TARGET", "OTHER", "OTHER", "TARGET", "OTHER", "OTHER", "OTHER"))
  result <- msh2_same_sample_membership(metadata, annotation, "TARGET")
  testthat::expect_identical(result$cell_id[result$marker], "a")
  testthat::expect_identical(result$cell_id[result$nonmarker], c("b", "c"))
  testthat::expect_identical(result$cell_id[result$unknown_TRD], c("d", "e"))
  testthat::expect_false(any(result$marker & result$nonmarker))
  annotation$cdr3[3] <- NA_character_
  incomplete <- msh2_same_sample_membership(metadata, annotation, "TARGET")
  testthat::expect_identical(incomplete$cell_id[incomplete$nonmarker], "b")
  testthat::expect_true(incomplete$unknown_TRD[3])
})
