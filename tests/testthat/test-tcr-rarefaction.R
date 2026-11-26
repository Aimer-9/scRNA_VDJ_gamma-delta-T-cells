load_test_downstream_functions("06_CDR3stat", envir = environment())

rarefaction_fixture <- function() {
  a <- data.frame(barcode = paste0("A_", 1:4), sample_name = "Blank_3", group = "Blank",
    chain = "TRD", cdr3 = c("CALDTTFPIGDRGYTDKLIF", "CALDTTFPIGDRGYTDKLIF", "D2", "D2"))
  ag <- transform(a, chain = "TRG", cdr3 = c("G1", "G2", "G1", "G2"))
  b <- data.frame(barcode = paste0("B_", 1:6), sample_name = "MSH2_3", group = "MSH2",
    chain = "TRD", cdr3 = c(rep("D1", 5), "D2"))
  bg <- transform(b[1:5, ], chain = "TRG", cdr3 = "G1")
  extra <- transform(a[2, ], cdr3 = "EXTRA_D")
  rbind(a, ag, b, bg, extra, a[1, ]) # Duplicate annotation must not add a membership.
}

testthat::test_that("rarefaction separates unique cells, clone memberships, and unambiguous pairs", {
  result <- prepare_tcr_rarefaction(rarefaction_fixture())
  a <- subset(result$audit, sample_name == "Blank_3" & chain == "TRD")
  testthat::expect_equal(a$unique_cells, 4)
  testthat::expect_equal(a$cell_cdr3_memberships, 5)
  testthat::expect_equal(a$multisequence_cells, 1)
  testthat::expect_equal(subset(result$audit, sample_name == "Blank_3" & chain == "TRD_TRG_pair")$unique_cells, 3)
  testthat::expect_equal(subset(result$audit, sample_name == "MSH2_3" & chain == "TRD_TRG_pair")$unique_cells, 5)
  testthat::expect_true("CALDTTFPIGDRGYTDKLIF" %in% result$pools[["Blank_3::TRD"]]$clone_names)
})

testthat::test_that("cell rarefaction is deterministic, uses separate depths, and preserves RNG state", {
  prepared <- prepare_tcr_rarefaction(rarefaction_fixture())
  set.seed(91)
  before <- .Random.seed
  result <- run_tcr_rarefaction(prepared, repeats = 8L, min_cells = 2L, curve_points = 3L)
  testthat::expect_identical(.Random.seed, before)
  repeated <- run_tcr_rarefaction(prepared, repeats = 8L, min_cells = 2L, curve_points = 3L)
  testthat::expect_identical(result$draws, repeated$draws)
  testthat::expect_equal(unique(subset(result$audit, chain == "TRD")$target_cells), 4)
  testthat::expect_equal(unique(subset(result$audit, chain == "TRG")$target_cells), 4)
  testthat::expect_equal(unique(subset(result$audit, chain == "TRD_TRG_pair")$target_cells), 3)
  testthat::expect_equal(nrow(result$standardized), 6 * 6) # samples x receptor types x metrics
  at_full <- subset(result$draws, sample_name == "Blank_3" & chain == "TRD" & sampled_cells == 4)
  testthat::expect_true(all(at_full$cell_cdr3_memberships == 5))
  testthat::expect_true(all(at_full$richness == 3))
  testthat::expect_true(all(subset(result$standardized, sample_name == "Blank_3")$lower ==
    subset(result$standardized, sample_name == "Blank_3")$upper))
  testthat::expect_true(all(result$standardized$lower <= result$standardized$median &
    result$standardized$median <= result$standardized$upper))
})

testthat::test_that("small samples and excessive requested depths affect only additional standardized results", {
  prepared <- prepare_tcr_rarefaction(rarefaction_fixture())
  original <- prepared
  result <- run_tcr_rarefaction(prepared, repeats = 2L, min_cells = 2L,
    depths = c(TRD = 5L), curve_points = 2L)
  testthat::expect_false(subset(result$audit, sample_name == "Blank_3" & chain == "TRD")$included_standardized)
  testthat::expect_true(subset(result$audit, sample_name == "MSH2_3" & chain == "TRD")$included_standardized)
  testthat::expect_equal(nrow(result$full), 6)
  testthat::expect_identical(prepared, original)
  small <- run_tcr_rarefaction(prepared, repeats = 2L, min_cells = 100L, curve_points = 2L)
  testthat::expect_equal(nrow(small$standardized), 0)
  testthat::expect_equal(nrow(small$full), 6)
  testthat::expect_true(nrow(small$summary) > 0)
  testthat::expect_error(run_tcr_rarefaction(prepared, depths = c(TRD = 1.5)), "positive named integers")
})

testthat::test_that("metric definitions retain the Gini boundary and coverage is explicitly optional", {
  monoclonal <- tcr_metrics_from_counts(20)
  testthat::expect_equal(unname(monoclonal[c("shannon", "gini")]), c(0, 0))
  testthat::expect_equal(unname(monoclonal["max_clone_fraction"]), 1)
  testthat::expect_equal(unname(tcr_metrics_from_counts(c(1, 1, 1))["shannon"]), log(3))
  result <- run_tcr_coverage(prepare_tcr_rarefaction(rarefaction_fixture()), min_cells = 2L, enabled = FALSE)
  testthat::expect_true(all(result$status$status == "Disabled by parameters"))
  testthat::expect_equal(nrow(result$estimates), 0)
})

testthat::test_that("missing receptor types retain zero eligibility and undefined diversity", {
  annotation <- subset(rarefaction_fixture(), sample_name == "Blank_3" & chain == "TRD")
  prepared <- prepare_tcr_rarefaction(annotation)
  result <- run_tcr_rarefaction(prepared, repeats = 2L, min_cells = 1L, curve_points = 2L)
  empty <- subset(result$full, chain != "TRD")
  testthat::expect_equal(empty$unique_cells, c(0, 0))
  testthat::expect_true(all(is.na(empty$shannon)))
  testthat::expect_true(all(result$standardized$chain == "TRD"))
  coverage <- run_tcr_coverage(prepared, min_cells = 1L, enabled = FALSE)
  testthat::expect_equal(coverage$status$eligible_samples, c(1, 0, 0))
})

testthat::test_that("lineages use annotation identity with independent sample/condition eligibility", {
  annotation <- rarefaction_fixture()
  metadata <- annotation[!duplicated(annotation$barcode), c("barcode", "sample_name", "group")]
  metadata$cell_type <- ifelse(metadata$barcode %in% c("A_1", "A_2", "A_3", "B_1"), "Naive Vd1", "Effector Vd2")
  strata <- prepare_tcr_lineages(annotation, metadata, "Naive Vd1", "Effector Vd2")
  testthat::expect_equal(length(strata$cell_sets$Vd1), 4)
  testthat::expect_equal(length(strata$cell_sets$Vd2), 6)
  results <- lapply(strata$cell_sets, function(cells) {
    prepared <- prepare_tcr_rarefaction(annotation[annotation$barcode %in% cells, ], strata$sample_reference)
    run_tcr_rarefaction(prepared, repeats = 2L, min_cells = 2L, curve_points = 2L)
  })
  testthat::expect_equal(unique(subset(results$Vd1$audit, chain == "TRD")$target_cells), 3)
  testthat::expect_equal(unique(subset(results$Vd2$audit, chain == "TRD")$target_cells), 5)
  testthat::expect_false(any(subset(results$Vd1$group_audit, group == "MSH2")$included_standardized))
  testthat::expect_true(any(subset(results$Vd2$group_audit, group == "MSH2")$included_standardized))
  testthat::expect_false(any(subset(results$Vd2$group_audit, group == "Blank")$included_standardized))
  # Restricting a condition changes only this additional analysis's scope.
  focused <- prepare_tcr_lineages(annotation, metadata, "Naive Vd1", "Effector Vd2", groups = "MSH2")
  testthat::expect_identical(focused$sample_reference$group, "MSH2")
  testthat::expect_equal(nrow(annotation), nrow(rarefaction_fixture()))
})

testthat::test_that("absent lineages retain zero-cell audits rather than fabricated diversity", {
  annotation <- rarefaction_fixture()
  metadata <- annotation[!duplicated(annotation$barcode), c("barcode", "sample_name", "group")]
  metadata$cell_type <- "Naive Vd1"
  strata <- prepare_tcr_lineages(annotation, metadata, "Naive Vd1", "Effector Vd2")
  testthat::expect_length(strata$cell_sets$Vd2, 0)
  prepared <- prepare_tcr_rarefaction(annotation[FALSE, ], strata$sample_reference)
  result <- run_tcr_rarefaction(prepared, repeats = 2L, min_cells = 1L, curve_points = 2L)
  testthat::expect_equal(nrow(result$audit), 6)
  testthat::expect_true(all(result$audit$unique_cells == 0))
  testthat::expect_true(all(is.na(result$full$shannon)))
  testthat::expect_false(any(result$group_audit$included_standardized))
})

testthat::test_that("condition minimums exclude weak groups without determining the common depth", {
  annotation <- rarefaction_fixture()
  annotation$group[annotation$sample_name == "MSH2_3"] <- "Blank"
  annotation$sample_name[annotation$sample_name == "MSH2_3"] <- "Blank_4"
  extra <- annotation[annotation$barcode %in% c("A_1", "A_2"), ]
  extra$barcode <- paste0("C_", extra$barcode)
  extra$sample_name <- "MSH2_3"
  extra$group <- "MSH2"
  result <- run_tcr_rarefaction(prepare_tcr_rarefaction(rbind(annotation, extra)),
    repeats = 2L, min_cells = 1L, curve_points = 2L, min_samples_per_group = 2L)
  testthat::expect_equal(unique(subset(result$audit, chain == "TRD")$target_cells), 4)
  testthat::expect_false(any(subset(result$audit, group == "MSH2")$included_standardized))
  testthat::expect_true(all(result$standardized$group == "Blank"))
  testthat::expect_equal(nrow(result$full), 9)
})
