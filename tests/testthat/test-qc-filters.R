load_test_downstream_functions("02_DataClean", envir = environment())

testthat::test_that("mitochondrial QC keeps the 20-percent boundary and audits missing measurements", {
  metadata <- data.frame(orig.ident = c(rep("A", 4), rep("B", 3), "C"),
    sample_name = c(rep("AB3_1", 4), rep("MSH2_3", 3), "PAN_1"),
    percent.mt = c(0, 19.9, 20, 20.1, NA_real_, Inf, 80, 19), row.names = paste0("cell", 1:8))
  original <- metadata
  plan <- percent_mt_filter_plan(metadata, 20)
  testthat::expect_identical(plan$cells, c("cell1", "cell2", "cell3", "cell8"))
  testthat::expect_identical(plan$removed$cell_id, c("cell4", "cell5", "cell6", "cell7"))
  testthat::expect_equal(sum(plan$removed$reason == "Missing/nonfinite percent.mt"), 2)
  testthat::expect_true(all(plan$removed$max_percent_mt == 20))
  testthat::expect_identical(metadata, original)
  baseline <- data.frame(sample_id = c("A", "B", "C"), sample_name = c("AB3_1", "MSH2_3", "PAN_1"), original_cells = c(10, 5, 2))
  stats <- filter_stats_by_sample(metadata, metadata[plan$cells, ], "percent_mt_cutoff", "is.finite(percent.mt) & percent.mt <= 20",
    stage_order = 3L, numerical_thresholds = c(percent_mt_lte = 20), original_sample_counts = baseline)
  testthat::expect_equal(stats$before_cells, c(4, 3, 1))
  testthat::expect_equal(stats$after_cells, c(3, 0, 1))
  testthat::expect_equal(stats$percent_removed_from_stage_input, c(25, 100, 0))
  testthat::expect_equal(stats$cumulative_retention_percent, c(30, 0, 50))
  testthat::expect_equal(stats$threshold_percent_mt_lte, rep(20, 3))
})

testthat::test_that("mitochondrial policy upgrades invalidate old or incomplete step-2 caches", {
  path <- tempfile(fileext = ".csv")
  testthat::expect_false(step2_mt_cache_matches(path, 20))
  complete <- data.frame(filter_name = c("percent_mt_cutoff", "limit_TRD_TRG_chains"),
    stage_order = c(3L, 5L), threshold_percent_mt_lte = c(20, NA_real_))
  write.csv(complete, path, row.names = FALSE)
  testthat::expect_true(step2_mt_cache_matches(path, 20))
  testthat::expect_false(step2_mt_cache_matches(path, 15))
  write.csv(complete[1, ], path, row.names = FALSE)
  testthat::expect_false(step2_mt_cache_matches(path, 20))
  complete$stage_order[1] <- NA_integer_
  write.csv(complete, path, row.names = FALSE)
  testthat::expect_false(step2_mt_cache_matches(path, 20))
})

testthat::test_that("QC handles empty removals and rejects invalid thresholds or schemas", {
  result <- percent_mt_filter_plan(data.frame(percent.mt = c(10, 20), row.names = c("a", "b")))
  testthat::expect_equal(nrow(result$removed), 0)
  testthat::expect_identical(result$cells, c("a", "b"))
  testthat::expect_error(percent_mt_filter_plan(data.frame(percent.mt = 1), 101), "between 0 and 100")
  testthat::expect_error(percent_mt_filter_plan(data.frame(percent.mt = "20")), "numeric percent.mt")
})
