load_test_downstream_functions("02_DataClean", envir = environment())

doublet_fixture <- function() {
  data.frame(orig.ident = rep(c("A", "B"), each = 5),
    sample_name = rep(c("AB3_1", "Unexpanded_4"), each = 5),
    trd = c(0:4, rep(1, 5)), trg = c(0, 1, 1, 2, 3, rep(1, 5)),
    scDblFinder.score = c(seq(0, 1, length.out = 5), rep(0.1, 5)),
    scDblFinder.class = c(rep("singlet", 3), rep("doublet", 2), rep("singlet", 5)),
    row.names = paste0("cell", 1:10))
}

testthat::test_that("pre-filter audit retains zero-chain and excess-chain cells and exact counts", {
  audit <- make_doublet_receptor_audit(doublet_fixture())
  testthat::expect_equal(nrow(audit), 10)
  testthat::expect_equal(audit$receptor_filter_status[1:5],
    c("No TRD/TRG", "Receptor filter passed", "Receptor filter passed", "Excess chains", "Excess chains"))
  testthat::expect_equal(audit$trd[5], 4)
  testthat::expect_equal(as.character(audit$trd_category[5]), "3+")
  testthat::expect_equal(sum(audit$receptor_filter_pass), 7)
  testthat::expect_equal(audit$cell_id, paste0("cell", 1:10))
})

testthat::test_that("summaries use all scored cells and distinguish prediction from removal", {
  audit <- make_doublet_receptor_audit(doublet_fixture())
  result <- summarise_doublet_receptor_audit(audit)
  testthat::expect_equal(result$samples$percent_predicted_doublets, c(40, 0))
  testthat::expect_equal(result$samples$percent_receptor_filter_removed, c(60, 0))
  testthat::expect_equal(result$samples$rho_TRD_vs_doublet_score[1], 1)
  testthat::expect_true(is.na(result$samples$rho_TRD_vs_doublet_score[2]))
  testthat::expect_equal(sum(result$combinations$cells), 10)
  testthat::expect_equal(as.numeric(tapply(result$combinations$percent_of_sample,
    result$combinations$sample_id, sum)), c(100, 100))
  testthat::expect_equal(result$combinations$percent_of_sample[result$combinations$sample_id == "A"], rep(20, 5))
  testthat::expect_equal(result$combinations$percent_of_sample[result$combinations$sample_id == "B"], 100)
  testthat::expect_equal(sum(result$exact_counts$cells), 10)
  testthat::expect_match(result$samples$doublet_action[1], "not removed")
  testthat::expect_equal(as.numeric(tapply(result$outcomes$percent_of_sample, result$outcomes$sample_id, sum)), c(100, 100))
})

testthat::test_that("diagnostic figures build from small data without requiring Seurat", {
  audit <- make_doublet_receptor_audit(doublet_fixture())
  plots <- plot_doublet_receptor_diagnostics(audit, summarise_doublet_receptor_audit(audit))
  labels <- ggplot2::ggplot_build(plots$grid)$data[[2L]]$label
  testthat::expect_equal(sort(labels), sort(c(rep("20.0%", 5), "100.0%")))
  for (plot in plots) {
    built <- ggplot2::ggplot_build(plot)
    testthat::expect_gt(length(built$data), 0)
    path <- tempfile(fileext = ".pdf")
    ggplot2::ggsave(path, plot, width = 12, height = 8)
    testthat::expect_gt(file.info(path)$size, 0)
  }
})
