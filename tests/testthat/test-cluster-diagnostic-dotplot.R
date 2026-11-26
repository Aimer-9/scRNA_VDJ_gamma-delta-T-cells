load_test_downstream_functions(NULL, envir = environment())

testthat::test_that('cluster dotplots include all clusters and summarize expression without changing identities', {
  testthat::skip_if_not_installed('Seurat')
  counts <- matrix(1,3,60,dimnames=list(c('CD3D','MS4A1','LYZ'),paste0('cell',1:60)))
  counts['MS4A1',1:20] <- 0
  object <- Seurat::NormalizeData(SeuratObject::CreateSeuratObject(Matrix::Matrix(counts, sparse=TRUE)), verbose=FALSE)
  object$diagnostic_cluster <- rep(c('0','9','11'),each=20)
  original_ids <- SeuratObject::Idents(object)
  directory <- tempfile()
  dir.create(directory)
  exported <- NULL
  saver <- function(plot,name,width,height,...) {
    exported <<- plot
    ggplot2::ggsave(file.path(directory,paste0(name,'.pdf')),plot,width=width,height=height)
  }
  result <- suppressWarnings(save_cluster_marker_dotplot(object,
    list(T=c('CD3D'), B=c('MS4A1','CD3D','MISSING'), Myeloid='LYZ'),
    'diagnostic_cluster',c('9','11'),'synthetic',directory,saver))
  testthat::expect_setequal(as.character(result$id),c('0','9','11'))
  testthat::expect_equal(result$pct.exp[result$features.plot=='MS4A1' & result$id=='0'],0)
  testthat::expect_equal(result$pct.exp[result$features.plot=='MS4A1' & result$id=='9'],100)
  testthat::expect_equal(nrow(result),9)
  testthat::expect_equal(result$selected_for_removal,as.character(result$id) %in% c('9','11'))
  testthat::expect_identical(SeuratObject::Idents(object),original_ids)
  testthat::expect_s3_class(exported,'ggplot')
  testthat::expect_gt(file.info(file.path(directory,'synthetic_contamination_marker_dotplot.pdf'))$size,0)
  # Annotation diagnostics share the helper without labeling any removal candidates.
  object$RNA_snn_res.0.4 <- object$diagnostic_cluster
  annotation_data <- suppressWarnings(save_cluster_marker_dotplot(object,
    list(T='CD3D',B='MS4A1'), 'RNA_snn_res.0.4', character(),
    'all_seurat_4_marker_dotplot_res_0_4', directory, saver))
  testthat::expect_false(any(annotation_data$selected_for_removal))
  testthat::expect_false(grepl('remove', exported$labels$subtitle, fixed=TRUE))
  testthat::expect_true(file.exists(file.path(directory,'all_seurat_4_marker_dotplot_res_0_4.csv')))
  testthat::expect_gt(file.info(file.path(directory,'all_seurat_4_marker_dotplot_res_0_4.pdf'))$size,0)

})

testthat::test_that('step 4 applies cell-type marker panels to every configured cluster resolution', {
  testthat::skip_if_not_installed('Seurat')
  set.seed(1234)
  counts <- matrix(rpois(3*60,3),3,60,
    dimnames=list(c('CD3D','MS4A1','LYZ'),paste0('cell',1:60)))
  object <- Seurat::NormalizeData(SeuratObject::CreateSeuratObject(Matrix::Matrix(counts,sparse=TRUE)),verbose=FALSE)
  columns <- paste0('RNA_snn_res.',seq(.1,.5,.1))
  for (i in seq_along(columns)) object[[columns[i]]] <- rep(as.character(0:i),length.out=60)
  scope <- new.env(parent=globalenv())
  load_test_downstream_functions('04_cellAnnotation',envir=scope)
  scope$cluster_dotplot_columns <- columns
  scope$grouped_features <- list(T='CD3D',B='MS4A1',Myeloid='LYZ')
  scope$table_dir <- tempfile();dir.create(scope$table_dir)
  scope$force_cell_annotation_plot <- TRUE
  exports <- character()
  scope$save_plot <- function(plot,filename,width,height,...) {
    exports <<- c(exports,filename)
    ggplot2::ggsave(file.path(scope$table_dir,paste0(filename,'.pdf')),plot,width=width,height=height)
  }
  suppressWarnings(scope$save_cluster_marker_dotplots(object,'all_seurat_4'))
  expected <- paste0('all_seurat_4_marker_dotplot_res_0_',1:5)
  testthat::expect_identical(exports,expected)
  for (i in seq_along(columns)) {
    data <- read.csv(file.path(scope$table_dir,paste0(expected[i],'.csv')))
    testthat::expect_identical(unique(data$cluster_column),columns[i])
    testthat::expect_equal(length(unique(data$id)),i+1)
    testthat::expect_setequal(data$features.plot,c('CD3D','MS4A1','LYZ'))
    testthat::expect_true(file.exists(file.path(scope$table_dir,paste0(expected[i],'.pdf'))))
  }
})
