testthat::test_that('four-TF Rmd settings and helper definitions match the Rscript implementation', {
  parameters <- test_parameters(13)
  scope <- test_step_helpers(13,parameters)
  testthat::expect_identical(parameters$tf_function_tfs,c('NFATC1','NR3C1','IRF1','TFDP1'))
  testthat::expect_identical(parameters$tf_function_min_cells,20L)
  testthat::expect_identical(parameters$tf_function_min_samples,4L)
  testthat::expect_identical(parameters$tf_function_chunk_cells,250L)
  testthat::expect_true(is.function(scope$run_tf_function_comparison))
  root <- file.path(architecture_root,'..','code','downstream','lib','steps','13_pySCENIC_visualization')
  files <- list.files(root,pattern='tf_function.*\\.R$',full.names=TRUE)
  testthat::expect_length(files,10)
  for (file in files) testthat::expect_identical(readLines(file),readLines(file.path(architecture_root,
    'lib','steps','13_pySCENIC_visualization',basename(file))))
})
