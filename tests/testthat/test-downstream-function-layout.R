lib_root <- normalizePath(testthat::test_path('..','..','code','downstream','lib'))

load_fixture_step <- function(step) {
  scope <- new.env(parent = globalenv())
  scope$downstream_lib_dir <- lib_root
  sys.source(file.path(lib_root,'load_step.R'), envir=scope)
  scope$load_downstream_step(step, lib_root, envir=scope)
  scope
}

testthat::test_that('each function file contains one named definition and entrypoints contain settings', {
  paths <- c(list.files(file.path(lib_root,'utils'),'\\.R$',full.names=TRUE),
    list.files(file.path(lib_root,'steps'),'\\.R$',recursive=TRUE,full.names=TRUE))
  valid <- vapply(paths,function(path){
    expressions <- parse(path,keep.source=FALSE)
    length(expressions)==1L && is.call(expressions[[1]]) &&
      identical(expressions[[1]][[1]],as.name('<-')) &&
      identical(as.character(expressions[[1]][[2]]),tools::file_path_sans_ext(basename(path))) &&
      identical(expressions[[1]][[3]][[1]],as.name('function'))
  },logical(1))
  testthat::expect_true(all(valid),info=paste(paths[!valid],collapse='\n'))
  mains <- list.files(dirname(lib_root),'^[0-9]+_.*\\.R$',full.names=TRUE)
  for (path in mains) {
    code <- readLines(path)
    definitions <- Filter(function(x) is.call(x) && identical(x[[1]],as.name('<-')) &&
      is.call(x[[3]]) && identical(x[[3]][[1]],as.name('function')), as.list(parse(path)))
    parts <- strsplit(tools::file_path_sans_ext(basename(path)), '_', fixed=TRUE)[[1L]]
    step <- paste0(sprintf('%02d',as.integer(parts[1L])), '_', paste(parts[-1L],collapse='_'))
    testthat::expect_equal(length(definitions),1L,info=path)
    testthat::expect_identical(as.character(definitions[[1L]][[2]]),paste0('run_',step))
    testthat::expect_false(file.exists(file.path(lib_root,'steps',step,paste0('run_',step,'.R'))))
    testthat::expect_true(any(grepl('run_downstream_step(',code,fixed=TRUE)),info=path)
  }
})

testthat::test_that('step loading is isolated and never starts an analysis', {
  three <- load_fixture_step('03_ClusterFiltering')
  four <- load_fixture_step('04_cellAnnotation')
  testthat::expect_true(exists('save_all_seurat_2_filter_diagnostics',three,inherits=FALSE))
  testthat::expect_false(exists('save_all_seurat_2_filter_diagnostics',four,inherits=FALSE))
  testthat::expect_true(exists('annotate_cell_types',four,inherits=FALSE))
  testthat::expect_false(exists('annotate_cell_types',three,inherits=FALSE))
  testthat::expect_false(exists('all_seurat_4',four,inherits=FALSE))
  testthat::expect_false(exists('all_seurat_2',three,inherits=FALSE))
  testthat::expect_identical(environment(three$save_cluster_umaps),three)
  testthat::expect_identical(environment(four$save_cluster_umaps),four)
  testthat::expect_false(exists('prepare_tcr_rarefaction',three,inherits=FALSE))
  six <- load_fixture_step('06_CDR3stat')
  testthat::expect_true(exists('prepare_tcr_rarefaction',six,inherits=FALSE))
})

testthat::test_that('workflow helpers can access intermediate values in their own step scope', {
  scope <- load_fixture_step('01_ReadData')
  scope$helper <- eval(quote(function() runtime_value),scope)
  scope$run_01_ReadData <- eval(quote(function() {
    runtime_value <- 42L
    observed <- helper()
  }),scope)
  scope$run_downstream_step('01_ReadData',envir=scope)
  testthat::expect_identical(scope$observed,42L)
  testthat::expect_identical(scope$runtime_value,42L)
})

testthat::test_that('a runtime lib symlink resolves utilities and the selected step', {
  directory <- tempfile('runtime-library-')
  dir.create(directory)
  testthat::skip_if_not(file.symlink(lib_root,file.path(directory,'lib')))
  scope <- new.env(parent=globalenv())
  scope$downstream_lib_dir <- file.path(directory,'lib')
  sys.source(file.path(scope$downstream_lib_dir,'load_step.R'),envir=scope)
  scope$load_downstream_step('02_DataClean',scope$downstream_lib_dir,envir=scope)
  testthat::expect_true(is.function(scope$percent_mt_filter_plan))
  testthat::expect_true(is.function(scope$write_tcr_pca_comparison))
  testthat::expect_equal(scope$color_sample_name[['AB3_1']],'#A1D99B')
})

testthat::test_that('editable settings evaluate without loading datasets and keep their previous defaults', {
  withr::local_dir(dirname(dirname(dirname(lib_root))))
  settings <- list()
  for (path in list.files('code/downstream','^[0-9]+_.*\\.R$',full.names=TRUE)) {
    scope <- new.env(parent=globalenv())
    scope$tribble <- tibble::tribble
    scope$`%>%` <- magrittr::`%>%`
    scope$filter <- dplyr::filter
    scope$pull <- dplyr::pull
    scope$brewer.pal <- RColorBrewer::brewer.pal
    for (expression in parse(path)) {
      call <- if (is.call(expression)) as.character(expression[[1]])[1] else ''
      if (call %in% c('rm','setwd','suppressPackageStartupMessages','options','set.seed','run_downstream_step')) next
      eval(expression,scope)
    }
    settings[[basename(path)]] <- scope
  }
  testthat::expect_identical(settings[['2_DataClean.R']]$max_percent_mt,20)
  testthat::expect_identical(settings[['3_ClusterFiltering.R']]$first_remove_clusters,c('10','11'))
  testthat::expect_identical(settings[['3_ClusterFiltering.R']]$second_remove_clusters,'10')
  testthat::expect_equal(settings[['4_cellAnnotation.R']]$cluster_resolutions,seq(.1,.5,.1))
  testthat::expect_identical(settings[['4_cellAnnotation.R']]$annotation_resolution,'RNA_snn_res.0.4')
  testthat::expect_match(settings[['4_cellAnnotation.R']]$seurat_4_marker_file,'res_0_4.csv',fixed=TRUE)
  testthat::expect_identical(settings[['4_cellAnnotation.R']]$annotation_cluster_map[['0']],'Memory Vd2')
  testthat::expect_true('TRDV1' %in% settings[['9_Vd1vs2.R']]$retained_marker_genes)
  testthat::expect_identical(settings[['13_pySCENIC_visualization.R']]$pyscenic_defaults$n_top_regulons,30L)
  testthat::expect_false(exists('all_seurat',settings[['1_ReadData.R']],inherits=FALSE))
})

testthat::test_that('shared-only loading needs no compatibility bundles or step implementation', {
  scope <- new.env(parent=globalenv())
  scope$downstream_lib_dir <- lib_root
  sys.source(file.path(lib_root,'load_step.R'),envir=scope)
  scope$load_downstream_utils(lib_root,envir=scope)
  testthat::expect_true(is.function(scope$save_plot))
  testthat::expect_true(is.function(scope$save_filter_stage_audits))
  testthat::expect_identical(scope$color_sample_name[['AB3_1']],'#A1D99B')
  testthat::expect_false(exists('plot_qc_violin',scope,inherits=FALSE))
  testthat::expect_false(exists('run_02_DataClean',scope,inherits=FALSE))
  testthat::expect_false(any(file.exists(file.path(lib_root,c('plotting_shared.R',
    'pre_exclusion_summary.R','doublet_receptor_diagnostics.R','bundles.R',
    'utils/load_downstream_bundle.R')))))
})
