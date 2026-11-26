load_test_downstream_functions(NULL, envir = environment())

testthat::test_that("filter statistics count cells per sample and use each stage's input denominator", {
  before <- data.frame(
    orig.ident = c("naive-4", "naive-4", "AB3-1", "AB3-1", "AB3-1"),
    sample_name = c("Naive_4", "Naive_4", "AB3_1", "AB3_1", "AB3_1")
  )
  after <- before[c(1, 3, 4), , drop = FALSE]
  result <- filter_stats_by_sample(before, after, "test_filter", "trd > 0")

  testthat::expect_equal(result$sample_id, c("naive-4", "AB3-1"))
  testthat::expect_equal(result$sample_name, c("Unexpanded_4", "AB3_1"))
  testthat::expect_equal(result$threshold, rep("trd > 0", 2))
  testthat::expect_equal(result$before_cells, c(2L, 3L))
  testthat::expect_equal(result$filtered_cells, c(1L, 1L))
  testthat::expect_equal(result$after_cells, c(1L, 2L))
  testthat::expect_equal(result$percent_filtered, c(50, 33.33))
  testthat::expect_equal(result$percent_remaining, c(50, 66.67))
})

testthat::test_that("filter statistics retain fully filtered samples", {
  before <- data.frame(orig.ident = c("A", "A", "B"), sample_name = c("A_1", "A_1", "B_1"))
  result <- filter_stats_by_sample(before, before[1, , drop = FALSE], "test_filter", "cluster != 10")

  testthat::expect_equal(result$after_cells, c(1L, 0L))
  testthat::expect_equal(result$percent_filtered, c(50, 100))

  next_stage <- filter_stats_by_sample(
    before[1, , drop = FALSE], before[1, , drop = FALSE],
    "next_filter", "trd <= 2", sample_reference = before
  )
  testthat::expect_equal(next_stage$before_cells, c(1L, 0L))
  testthat::expect_equal(next_stage$filtered_cells, c(0L, 0L))
  testthat::expect_true(is.na(next_stage$percent_filtered[2]))
})

testthat::test_that("cumulative retention uses pre-exclusion counts across later stages", {
  original <- data.frame(sample_id = c("A", "Blank-2", "zero"),
    sample_name = c("AB3_1", "Blank_2", "Zero_1"), original_cells = c(10, 3, 0))
  before <- data.frame(orig.ident = rep("A", 4), sample_name = rep("AB3_1", 4))
  result <- filter_stats_by_sample(before, before[1:2, ], "remove_cluster", "resolution 0.3 excludes 9/11",
    original_sample_counts = original, stage_order = 6L,
    numerical_thresholds = c(cluster_resolution = 0.3), removed_cluster_ids = c("9", "11"))
  testthat::expect_equal(result$stage_order, rep(6L, 3))
  testthat::expect_equal(result$original_cells, c(10, 3, 0))
  testthat::expect_equal(result$percent_removed_from_stage_input[1], 50)
  testthat::expect_equal(result$cumulative_retention_percent, c(20, 0, NA_real_))
  testthat::expect_equal(result$cumulative_removed_cells, c(8, 3, 0))
  testthat::expect_equal(result$threshold_cluster_resolution, rep(0.3, 3))
  testthat::expect_equal(result$removed_cluster_ids, rep("9;11", 3))
  testthat::expect_true(all(is.na(result$threshold_trd_lte)))
  testthat::expect_error(filter_stats_by_sample(before, before[1:2, ], "bad", "test",
    original_sample_counts = transform(original, original_cells = c(1, 3, 0))), "exceed")
  testthat::expect_error(filter_stats_by_sample(before, before[1:2, ], "bad", "test", stage_order = 2L,
    original_sample_counts = transform(original, original_cells = c(1, 3, 0))),
    "A \\(AB3_1\\): original=1, before=4, after=2")
})

testthat::test_that("numeric thresholds and combined CSV preserve their types and stage order", {
  before <- data.frame(orig.ident = rep("A", 4), sample_name = rep("AB3_1", 4))
  first <- filter_stats_by_sample(before, before[1:3, ], "presence", "trd > 0 | trg > 0",
    stage_order = 3L, numerical_thresholds = c(trd_gt = 0, trg_gt = 0))
  second <- filter_stats_by_sample(before[1:3, ], before[1:2, ], "max_chains", "trd <= 2 & trg <= 2",
    stage_order = 4L, numerical_thresholds = c(trd_lte = 2, trg_lte = 2), sample_reference = before)
  directory <- tempfile("filter-stats-")
  dir.create(directory)
  write_filter_stats(dplyr::bind_rows(first, second), file.path(directory, "2_DataClean_filter_stats_by_sample.csv"))
  actual <- read.csv(file.path(directory, "filtering_stats_by_sample.csv"))
  testthat::expect_equal(actual$stage_order, c(3L, 4L))
  testthat::expect_equal(actual$cumulative_retention_percent, c(75, 50))
  testthat::expect_equal(actual$threshold_trd_lte, c(NA_real_, 2))
  testthat::expect_type(actual$threshold_trd_lte, "integer")
  testthat::expect_equal(actual$before_cells - actual$after_cells, actual$filtered_cells)
})
