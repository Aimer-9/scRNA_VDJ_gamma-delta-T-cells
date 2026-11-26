testthat::test_that('publication typography clamps text while preserving hidden axes and data markers', {
  scope <- new.env(parent=globalenv())
  load_test_downstream_functions(envir=scope)
  original <- ggplot2::ggplot(data.frame(x=1:2,y=1:2,label=c('A','B')),ggplot2::aes(x,y)) +
    ggplot2::geom_point(size=1) + ggplot2::geom_text(ggplot2::aes(label=label),size=2,family='serif') +
    ggplot2::theme_bw(base_size=10) + ggplot2::theme(axis.text.x=ggplot2::element_blank(),
      axis.text.y=ggplot2::element_text(size=8),plot.title=ggplot2::element_text(size=18))
  plot <- scope$enforce_publication_typography(original)
  built <- ggplot2::ggplot_build(plot)
  testthat::expect_true(all(built$data[[2]]$size*ggplot2::.pt>=12))
  testthat::expect_true(all(built$data[[2]]$family=='Arial'))
  testthat::expect_true(all(built$data[[1]]$size==1))
  testthat::expect_s3_class(plot$theme$axis.text.x,'element_blank')
  testthat::expect_gte(plot$theme$axis.text.y$size,12)
  testthat::expect_equal(plot$theme$plot.title$size,18)
  testthat::expect_equal(original$layers[[2]]$aes_params$size,2)
  testthat::expect_equal(scope$publication_font_family(),'Arial')
})

testthat::test_that('comparison brackets retain thin strokes while their labels meet the font minimum', {
  testthat::skip_if_not_installed('ggpubr')
  scope <- new.env(parent=globalenv())
  load_test_downstream_functions(envir=scope)
  data <- data.frame(group=rep(c('A','B'),each=4),value=c(1:4,5:8))
  base <- ggplot2::ggplot(data,ggplot2::aes(group,value)) + ggplot2::geom_boxplot()
  plots <- list(
    base + ggpubr::stat_compare_means(comparisons=list(c('A','B')),bracket.size=.3,size=2),
    base + ggpubr::stat_pvalue_manual(data.frame(group1='A',group2='B',y.position=7,p=.05),
      label='p',bracket.size=.3,size=2))
  text_aes <- c('textsize','label.size')
  for(i in seq_along(plots)) {
    plot <- scope$enforce_publication_typography(plots[[i]])
    built <- ggplot2::ggplot_build(plot)$data[[2]]
    testthat::expect_true(all(built$size==.3))
    testthat::expect_true(all(built[[text_aes[i]]]*ggplot2::.pt>=12))
    testthat::expect_true(all(built$family=='Arial'))
    # Repeated enforcement during multi-format export must remain stable.
    repeated <- ggplot2::ggplot_build(scope$enforce_publication_typography(plot))$data[[2]]
    testthat::expect_equal(repeated$size,built$size)
  }
})
