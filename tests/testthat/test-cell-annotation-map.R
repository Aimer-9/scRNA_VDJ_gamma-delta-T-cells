testthat::test_that('resolution 0.4 labels every requested cluster and refreshes old annotations', {
  testthat::skip_if_not_installed('Seurat')
  scope <- new.env(parent=globalenv())
  load_test_downstream_functions('04_cellAnnotation',envir=scope)
  path <- testthat::test_path('..','..','code','downstream','4_cellAnnotation.R')
  for (expression in parse(path)) {
    if (is.call(expression) && identical(expression[[1]],as.name('<-')) &&
        is.symbol(expression[[2]]) && as.character(expression[[2]]) %in%
          c('annotation_resolution','annotation_cluster_map')) eval(expression,scope)
  }
  expected <- c('Memory Vd2','ZOL Effector Vd2','PAN Effector Vd2','Effector Vd1',
    'PAN Effector Vd2','Pre-activated Vd1','Effector Vd1','Effector Vd1','Naive Vd1',
    'PAN Effector Vd2','Pre-activated Vd2','PAN Effector Vd2','Pre-activated Vd1','ZOL FOXP3+ Vd2')
  counts <- Matrix::Matrix(matrix(1,5,14,
    dimnames=list(paste0('GENE',1:5),paste0('cell',0:13))),sparse=TRUE)
  object <- SeuratObject::CreateSeuratObject(counts)
  object$RNA_snn_res.0.3 <- rep('0',14)
  object$RNA_snn_res.0.4 <- as.character(0:13)
  object$cell_type <- rep('old label',14)
  checkpoint <- tempfile(fileext='.rds')
  result <- suppressMessages(scope$refresh_cell_annotation(object,checkpoint))
  testthat::expect_identical(as.character(result$cell_type),expected)
  testthat::expect_identical(as.character(SeuratObject::Idents(result)),expected)
  testthat::expect_identical(as.character(readRDS(checkpoint)$cell_type),expected)
  testthat::expect_equal(SeuratObject::LayerData(result,layer='counts'),counts)
  testthat::expect_identical(scope$normalise_cell_type_values(c('Effector Memory Vd2','Memory Vd2',NA_character_)),
    c('Memory Vd2','Memory Vd2',NA_character_))
  object$RNA_snn_res.0.4[1] <- '14'
  testthat::expect_error(scope$annotate_cell_types(object),'Unmapped annotation clusters: 14')
})
