load_test_downstream_functions("01_ReadData", envir = environment())

testthat::test_that('productivity bars distinguish contigs from GEX cells and pool group counts', {
  annotation <- data.frame(barcode = c('a1','a1','a2','outside','b1'),
    sample_name = c(rep('A',4),'B'), group = 'PAN',
    productive = c('true','true','false','true','false'))
  metadata <- data.frame(barcode = c('a1','a2','a3','b1'),
    sample_name = c('A','A','A','B'), group = 'PAN')
  sample <- productive_bar_counts(annotation, metadata)
  group <- productive_bar_counts(annotation, metadata, 'group')
  yes <- subset(sample, productive == 'Productive')
  testthat::expect_equal(yes$count, c(3,1,0,0))
  testthat::expect_equal(yes$denominator, c(4,3,1,1))
  testthat::expect_equal(yes$percent, c(75,100/3,0,0))
  pooled <- subset(group, productive == 'Productive')
  testthat::expect_equal(pooled$count, c(3,1))
  testthat::expect_equal(pooled$denominator, c(5,4))
  testthat::expect_equal(pooled$percent, c(60,25))
  testthat::expect_equal(as.numeric(tapply(sample$percent,
    list(sample$category, sample$metric), sum)), rep(100,4))
  for (counts in list(sample,group)) {
    plot <- make_productive_count_plot(counts)
    built <- ggplot2::ggplot_build(plot)
    testthat::expect_equal(nrow(built$data[[2L]]), nrow(counts))
    testthat::expect_equal(sort(built$data[[2L]]$label), sort(counts$percent_label))
    path <- tempfile(fileext = '.pdf')
    ggplot2::ggsave(path, plot, width = 16, height = 8)
    testthat::expect_gt(file.info(path)$size, 0)
  }
})
