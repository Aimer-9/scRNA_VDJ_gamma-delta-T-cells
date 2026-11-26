testthat::test_that('workflow settings are read without executing analysis code', {
  scope <- new.env(parent=globalenv())
  load_test_downstream_functions(envir=scope)
  path <- tempfile(fileext='.R')
  writeLines(c('stop("must never execute")','threshold <- 20','clusters <- c("10","11")','unsafe <- system("false")'),path)
  testthat::expect_equal(scope$read_qc_workflow_setting(path,'threshold'),20)
  testthat::expect_identical(scope$read_qc_workflow_setting(path,'clusters'),c('10','11'))
  testthat::expect_error(scope$read_qc_workflow_setting(path,'unsafe'),'literal')
})

qc_count_fixture <- function() {
  data.frame(stage_order=1:8,before_cells=c(10000,9500,9500,9000,8000,7000,7000,6500),
    after_cells=c(9500,9500,9000,8000,7000,7000,6500,6000),filtered_cells=c(500,0,500,1000,1000,0,500,500))
}

testthat::test_that('publication workflow contains only filtering stages and reconciled cell counts', {
  scope <- new.env(parent=globalenv());load_test_downstream_functions(envir=scope)
  repo <- normalizePath(testthat::test_path('..','..'))
  template <- scope$qc_workflow_stages(repo)
  testthat::expect_identical(template$stage_order,c(1L,3L,4L,5L,7L,8L))
  testthat::expect_true(all(!template$counts_available))
  path <- tempfile(fileext='.csv');stats <- qc_count_fixture();write.csv(stats,path,row.names=FALSE)
  observed <- scope$qc_workflow_stages(repo,stats_csv=path)
  testthat::expect_equal(observed$after_cells,c(9500,9000,8000,7000,6500,6000))
  testthat::expect_equal(tail(observed$cumulative_retention_percent,1),60)
  testthat::expect_equal(observed$percent_removed[1],5)
  testthat::expect_equal(sum(observed$filtered_cells)+tail(observed$after_cells,1),10000)
  stats$after_cells[2] <-9400;stats$filtered_cells[2] <-100;stats$before_cells[3] <-9400;stats$filtered_cells[3] <-400
  write.csv(stats,path,row.names=FALSE)
  with_recheck <- scope$qc_workflow_stages(repo,stats_csv=path)
  testthat::expect_true(2L %in% with_recheck$stage_order)
})

testthat::test_that('workflow rejects missing or mismatched counts and aggregates sample audits', {
  scope <- new.env(parent=globalenv());load_test_downstream_functions(envir=scope)
  path <- tempfile(fileext='.csv');stats <- qc_count_fixture()
  write.csv(stats[-8,],path,row.names=FALSE)
  testthat::expect_error(scope$read_qc_workflow_counts(path),'requires filtering stages')
  bad <- stats;bad$before_cells[3] <-9501;bad$filtered_cells[3] <-501
  write.csv(bad,path,row.names=FALSE)
  testthat::expect_error(scope$read_qc_workflow_counts(path),'not continuous')
  samples <- rbind(transform(stats,sample_id='A'),transform(stats,sample_id='B'))
  write.csv(samples,path,row.names=FALSE)
  combined <- scope$read_qc_workflow_counts(path)
  testthat::expect_equal(combined$after_cells,2*stats$after_cells)
})
