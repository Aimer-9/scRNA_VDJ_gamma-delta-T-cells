comparison_fixture <- function(groups) {
  data <- expand.grid(group=rev(groups),metric=c('richness','shannon','gini','max_clone_fraction'),
    chain=c('TRD','TRG','TRD_TRG_pair'),stringsAsFactors=FALSE)
  data$sample_name <- paste0(data$group,'_1')
  data$median <- c(richness=12,shannon=1.5,gini=.3,max_clone_fraction=.5)[data$metric]
  data$lower <- data$median*.9
  data$upper <- data$median*1.1
  data$full_value <- data$median*1.05
  list(standardized=data)
}

testthat::test_that('full-versus-rarefied points use condition order and method colors/shapes', {
  scope <- new.env(parent=globalenv())
  load_test_downstream_functions('06_CDR3stat',envir=scope)
  result <- comparison_fixture(scope$group_levels)
  original <- result
  plot <- scope$plot_full_vs_rarefied(result)
  built <- ggplot2::ggplot_build(plot)
  expected <- c('Unexpanded','Blank','AB3','ZOL','PAN','MSH2')
  testthat::expect_identical(levels(plot$data$group),expected)
  testthat::expect_identical(built$layout$panel_params[[1]]$x$get_labels(),expected)
  testthat::expect_identical(unname(built$plot$scales$get_scales('colour')$map(c('Full data','Sampling'))),
    c('#0072B2','#D55E00'))
  testthat::expect_setequal(built$data[[3]]$colour,c('#0072B2','#D55E00'))
  testthat::expect_setequal(built$data[[3]]$shape,c(16,17))
  testthat::expect_equal(length(unique(built$data[[3]]$size)),1)
  testthat::expect_equal(plot$theme$axis.text.x$size,14)
  testthat::expect_equal(plot$theme$legend.text$size,14)
  testthat::expect_equal(plot$theme$strip.text$size,14)
  testthat::expect_equal(as.numeric(plot$theme$panel.spacing),1.5)
  testthat::expect_identical(result,original)
  testthat::expect_error(scope$plot_full_vs_rarefied(result,font_size=12),'exceed 12')
})

testthat::test_that('publication exports preserve the comparison font above shared defaults', {
  scope <- new.env(parent=globalenv())
  load_test_downstream_functions('06_CDR3stat',envir=scope)
  plot <- scope$plot_full_vs_rarefied(comparison_fixture(scope$group_levels))
  seen <- list()
  testthat::local_mocked_bindings(ggsave=function(filename,plot,...) {
    seen[[length(seen)+1L]] <<- plot
    invisible(NULL)
  },.package='ggplot2')
  scope$write_publication_plot(plot,c('unused.png','unused.pdf','unused.svg'),16,12)
  testthat::expect_length(seen,3)
  for (saved in seen) {
    testthat::expect_equal(saved$theme$legend.text$size,14)
    testthat::expect_equal(saved$theme$strip.text$size,14)
    testthat::expect_equal(saved$theme$plot.subtitle$size,14)
    testthat::expect_equal(saved$theme$plot.title$size,16)
  }
})
