baseline_pair_fixture <- function() {
  list(pairs=data.frame(lineage=c(rep('Vd1',11),rep('Vd2',3),'Both','Both'),
    group=c(rep('Unexpanded',5),rep('AB3',2),rep('ZOL',3),'PAN','Unexpanded','PAN','PAN','Unexpanded','AB3'),
    clonotype=c('A','B','C','D','A','A','E','B','C','F','X','R','R','S','DUAL','DUAL'),
    sample_name=c('U1','U1','U1','U1','U2','A1','A1','Z1','Z1','Z1','P1','U1','P1','P1','U1','A1'),stringsAsFactors=FALSE))
}

testthat::test_that('baseline bar percentages use distinct paired clones and directional denominators', {
  scope <- new.env(parent=globalenv());load_test_downstream_functions('07_CDR3betweenSamples',envir=scope)
  result <- scope$summarise_baseline_paired_overlap(baseline_pair_fixture())
  ab3 <- result[result$lineage=='Vd1' & result$culture=='AB3',]
  testthat::expect_equal(ab3$shared_clonotypes,c(1L,1L))
  testthat::expect_equal(ab3$percentage,c(25,50))
  testthat::expect_equal(ab3$baseline_paired_cells,c(5L,5L))
  testthat::expect_equal(ab3$baseline_clonotypes,c(4L,4L))
  zol <- result[result$lineage=='Vd1' & result$culture=='ZOL',]
  testthat::expect_equal(zol$percentage,c(50,200/3))
  pan <- result[result$lineage=='Vd2' & result$culture=='PAN',]
  testthat::expect_equal(pan$percentage,c(100,50))
  missing <- result[result$lineage=='Vd2' & result$culture=='ZOL',]
  testthat::expect_equal(missing$percentage[1],0)
  testthat::expect_true(is.na(missing$percentage[2]))
  testthat::expect_equal(nrow(result),20L)
})

testthat::test_that('empty pair sets remain explicit and baseline cannot be its own target', {
  scope <- new.env(parent=globalenv());load_test_downstream_functions('07_CDR3betweenSamples',envir=scope)
  prepared <- baseline_pair_fixture();prepared$pairs <- prepared$pairs[FALSE,]
  result <- scope$summarise_baseline_paired_overlap(prepared)
  testthat::expect_true(all(is.na(result$percentage)))
  testthat::expect_true(all(result$shared_clonotypes==0))
  testthat::expect_error(scope$summarise_baseline_paired_overlap(prepared,cultures='Unexpanded'),'distinct non-baseline')
})


testthat::test_that('Blank and MSH2 are included with the shared culture order', {
  scope <- new.env(parent=globalenv());load_test_downstream_functions('07_CDR3betweenSamples',envir=scope)
  prepared <- baseline_pair_fixture()
  control <- prepared$pairs[prepared$pairs$group=='AB3' & prepared$pairs$lineage=='Vd1',]
  blank <- control;blank$group <- 'Blank';blank$sample_name <- 'Blank_3'
  msh2 <- control;msh2$group <- 'MSH2';msh2$sample_name <- 'MSH2_3'
  prepared$pairs <- rbind(prepared$pairs,blank,msh2)
  result <- scope$summarise_baseline_paired_overlap(prepared)
  testthat::expect_identical(unique(result$culture),c('Blank','AB3','ZOL','PAN','MSH2'))
  for(group in c('Blank','MSH2')) testthat::expect_equal(result$percentage[result$culture==group & result$lineage=='Vd1'],c(25,50))
})

testthat::test_that('selected view retains exact percentages and only requested cultures per lineage', {
  scope <- new.env(parent=globalenv());load_test_downstream_functions('07_CDR3betweenSamples',envir=scope)
  data <- scope$summarise_baseline_paired_overlap(baseline_pair_fixture())
  scope$table_dir <- tempfile();dir.create(scope$table_dir)
  captured <- NULL
  scope$save_plot <- function(plot,...) { captured <<- plot;invisible(NULL) }
  selected <- scope$save_selected_baseline_paired_overlap(data)
  expected <- data[(data$lineage=='Vd1' & data$culture %in% c('AB3','PAN')) |
    (data$lineage=='Vd2' & data$culture %in% c('ZOL','PAN')),]
  testthat::expect_identical(selected,expected)
  testthat::expect_equal(nrow(selected),8L)
  built <- ggplot2::ggplot_build(captured)
  testthat::expect_identical(built$layout$panel_params[[1]]$x$get_labels(),c('AB3','PAN'))
  testthat::expect_identical(built$layout$panel_params[[2]]$x$get_labels(),c('ZOL','PAN'))
  testthat::expect_equal(nrow(built$data[[1]]),8L)
})
