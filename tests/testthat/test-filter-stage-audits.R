load_test_downstream_functions(NULL, envir = environment())

testthat::test_that('removal pies use the stage removed-cell denominator and retain zero-removal samples in tables', {
  stats <- data.frame(stage_order=rep(c(1L,2L,3L),each=3),
    filter_name=rep(c('sample_exclusion','no_change','mt'),each=3),rule='rule',
    sample_id=rep(c('A','B','Blank-2'),3),sample_name=rep(c('AB3_1','PAN_1','Blank_2'),3),
    before_cells=c(100,20,5,100,20,0,100,20,0),
    after_cells=c(100,20,0,100,20,0,70,10,0),
    filtered_cells=c(0,0,5,0,0,0,30,10,0),
    original_cells=rep(c(100,20,5),3))
  out <- tempfile();dir.create(out)
  plots <- list()
  saver <- function(plot,filename,width,height,...) {
    plots[[filename]] <<- plot
    ggplot2::ggsave(file.path(out,paste0(filename,'.pdf')),plot,width=width,height=height)
  }
  palette <- c(AB3_1='#A1D99B',PAN_1='#FB9A99',Blank_2='#BDBDBD')
  scope <- new.env(parent=environment(save_filter_stage_audits))
  scope$color_sample_name <- palette
  writer <- save_filter_stage_audits
  environment(writer) <- scope
  summary <- writer(stats,out,saver)
  testthat::expect_equal(summary$filtered_cells,c(5,0,40))
  testthat::expect_equal(summary$percent_removed_from_stage_input,c(4,0,100/3))
  actual <- read.csv(file.path(out,'filter_stage_03_mt_removed_by_sample.csv'))
  testthat::expect_equal(actual$percent_of_stage_removed_cells,c(75,25,0))
  testthat::expect_equal(actual$sample_id,c('A','B','Blank-2'))
  testthat::expect_equal(actual$percent_removed_of_sample_total,c(30,50,0))
  testthat::expect_equal(actual$sample_total_cells,c(100,20,5))
  testthat::expect_match(plots[[3L]]$data$label[1],'30.0% of sample',fixed=TRUE)
  legend_labels <- plots[[3L]]$scales$get_scales('fill')$labels
  testthat::expect_match(unname(legend_labels['A']),'75.0% of removed; 30.0% of sample total',fixed=TRUE)
  testthat::expect_equal(sum(actual$percent_of_stage_removed_cells),100)
  zero <- read.csv(file.path(out,'filter_stage_02_no_change_removed_by_sample.csv'))
  testthat::expect_true(all(is.na(zero$percent_of_stage_removed_cells)))
  testthat::expect_equal(length(plots),3)
  testthat::expect_match(ggplot2::ggplot_build(plots[[2L]])$data[[1L]]$label,'No cells removed')
  testthat::expect_equal(nrow(plots[[3L]]$data),2)
  testthat::expect_equal(unname(ggplot2::ggplot_build(plots[[3L]])$plot$scales$get_scales('fill')$map(c('A','B'))),
    unname(palette[c('AB3_1','PAN_1')]))
  testthat::expect_equal(unname(ggplot2::ggplot_build(plots[[1L]])$plot$scales$get_scales('fill')$map('Blank-2')),
    unname(palette['Blank_2']))
  testthat::expect_equal(length(list.files(out,pattern='pdf$')),3)
  testthat::expect_gt(min(file.info(list.files(out,pattern='pdf$',full.names=TRUE))$size),0)
})

testthat::test_that('sample-total and stage-input removal rates have distinct denominators', {
  stats <- data.frame(stage_order=3L,filter_name='mt',rule='percent.mt <= 20',
    sample_id='A',sample_name='AB3_1',before_cells=80,after_cells=40,
    filtered_cells=40,original_cells=100)
  out <- tempfile();dir.create(out)
  captured <- NULL
  saver <- function(plot,...) captured <<- plot
  save_filter_stage_audits(stats,out,saver)
  actual <- read.csv(file.path(out,'filter_stage_03_mt_removed_by_sample.csv'))
  testthat::expect_equal(actual$percent_of_stage_removed_cells,100)
  testthat::expect_equal(actual$percent_removed_of_sample_total,40)
  testthat::expect_equal(actual$percent_removed_from_stage_input,50)
  testthat::expect_match(captured$labels$caption,'original step-1 GEX',fixed=TRUE)
  fallback <- stats[,setdiff(names(stats),'original_cells')]
  save_filter_stage_audits(fallback,out,saver)
  actual <- read.csv(file.path(out,'filter_stage_03_mt_removed_by_sample.csv'))
  testthat::expect_equal(actual$percent_removed_of_sample_total,50)
  testthat::expect_match(captured$labels$caption,'original baseline unavailable',fixed=TRUE)
  zero <- transform(stats,before_cells=0,after_cells=0,filtered_cells=0,original_cells=0)
  save_filter_stage_audits(zero,out,saver)
  actual <- read.csv(file.path(out,'filter_stage_03_mt_removed_by_sample.csv'))
  testthat::expect_true(is.na(actual$percent_removed_of_sample_total))
  testthat::expect_true(is.na(actual$percent_removed_from_stage_input))
})
