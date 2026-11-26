testthat::test_that('step-4 TRDV violins use RNA expression for every cell and grouping', {
  testthat::skip_if_not_installed('Seurat')
  testthat::skip_if_not_installed('SeuratExtend')
  scope <- new.env(parent=globalenv())
  load_test_downstream_functions('04_cellAnnotation',envir=scope)
  set.seed(1234)
  counts <- matrix(rpois(6*60,3)+1,6,60,
    dimnames=list(c('TRDV1','TRDV2',paste0('GENE',1:4)),paste0('cell',1:60)))
  counts['TRDV1',31:60] <- 0
  counts['TRDV2',1:30] <- 0
  object <- Seurat::NormalizeData(SeuratObject::CreateSeuratObject(Matrix::Matrix(counts,sparse=TRUE)),verbose=FALSE)
  object$cell_type <- rep(c('Memory Vd2','Effector Vd1'),each=30)
  columns <- paste0('RNA_snn_res.',seq(.1,.5,.1))
  for (i in seq_along(columns)) object[[columns[i]]] <- rep(as.character(0:i),length.out=60)
  scope$trdv_violin_features <- c('TRDV1','TRDV2')
  scope$trdv_violin_group_columns <- c('cell_type',columns)
  scope$force_cell_annotation_plot <- TRUE
  scope$save_plot <- function(plot,filename,width,height,...) {
    plots[[filename]] <<- plot
    ggplot2::ggsave(file.path(out,paste0(filename,'.pdf')),plot,width=width,height=height)
  }
  plots <- list();out <- tempfile();dir.create(out)
  files <- suppressWarnings(scope$save_trdv_expression_violins(object))
  testthat::expect_length(files,6)
  testthat::expect_identical(files[1],'all_seurat_4_TRDV1_TRDV2_expression_violin_celltype')
  testthat::expect_identical(files[-1],paste0('all_seurat_4_TRDV1_TRDV2_expression_violin_cluster_res_0_',1:5))
  for (plot in plots) {
    testthat::expect_equal(nrow(plot$data),120)
    testthat::expect_equal(sum(plot$data$value==0),60)
    testthat::expect_setequal(as.character(plot$data$feature),c('TRDV1','TRDV2'))
  }
  testthat::expect_equal(length(list.files(out,pattern='pdf$')),6)
  testthat::expect_equal(SeuratObject::LayerData(object,layer='counts'),Matrix::Matrix(counts,sparse=TRUE))
})
