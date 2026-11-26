testthat::test_that('MSH2_3 negatives are distinct from other-sample Control and state references', {
  scope <- new.env(parent=globalenv())
  load_test_downstream_functions('11_MSH2',envir=scope)
  scope$str_detect <- stringr::str_detect
  scope$msh2_same_sample_name <- 'MSH2_3'
  scope$msh2_marker_cdr3 <- 'TARGET'
  scope$nonmarker_control_groups <- c('Blank','MSH2')
  scope$msh2_other_vd1_label <- 'Other pre-activated Vδ1'
  metadata <- data.frame(barcode=letters[1:7],sample_name=c('MSH2_3','MSH2_3','MSH2_4','Blank_3','Unexpanded_4','AB3_1','MSH2_3'),
    group=c('MSH2','MSH2','MSH2','Blank','Unexpanded','AB3','MSH2'),
    cell_type=c('Effector Vd1','Naive Vd1','Pre-activated Vd1','Pre-activated Vd1','Naive Vd1','Effector Vd1','Effector Vd1'),
    row.names=letters[1:7])
  annotation <- data.frame(barcode=letters[1:6],chain='TRD',cdr3=c('TARGET',rep('OTHER',5)),productive='true')
  labels <- scope$get_msh2_comparison_labels(metadata,data.frame(barcode='a'),annotation)
  testthat::expect_identical(labels$MSH2_marker_group,c('Marker','Non-Marker','Control','Control','Naive','Effector',NA_character_))
  testthat::expect_identical(labels$MSH2_marker_cdr3,c('Marker','Non-Marker','Control','Control',NA_character_,NA_character_,NA_character_))
  testthat::expect_true(labels$unknown_TRD[7])
})

testthat::test_that('Hallmark contrasts preserve cell names and ignore unlabelled cells', {
  scope <- new.env(parent=asNamespace('dplyr'))
  load_test_downstream_functions('11_MSH2',envir=scope)
  scores <- matrix(1:8,nrow=2,dimnames=list(c('P1','P2'),letters[1:4]))
  groups <- factor(c('Marker','Control','Control',NA),levels=c('Marker','Control'))
  result <- scope$calculate_hallmark_delta(scores,groups,'Marker','Control','marker_vs_control')
  testthat::expect_equal(nrow(result),2L)
  testthat::expect_true(all(result$n_ident_1==1L & result$n_ident_2==2L))
  testthat::expect_equal(unname(result$delta),c(-3,-3))
})

testthat::test_that('pre-activated Vd1 from other cultures have a separate label from restricted controls', {
  scope <- new.env(parent=globalenv())
  load_test_downstream_functions('11_MSH2',envir=scope)
  scope$str_detect <- stringr::str_detect
  scope$msh2_same_sample_name <- 'MSH2_3'
  scope$msh2_marker_cdr3 <- 'TARGET'
  scope$nonmarker_control_groups <- c('Blank','MSH2')
  scope$msh2_other_vd1_label <- 'Other pre-activated Vδ1'
  metadata <- data.frame(barcode=letters[1:6],sample_name=c('AB3_1','ZOL_6','PAN_1','Unexpanded_4','MSH2_3','PAN_2'),
    group=c('AB3','ZOL','PAN','Unexpanded','MSH2','PAN'),
    cell_type=c(rep('Pre-activated Vd1',5),'PAN Effector Vd2'),row.names=letters[1:6])
  annotation <- data.frame(barcode=letters[1:4],chain='TRD',cdr3='OTHER',productive='true')
  labels <- scope$get_msh2_comparison_labels(metadata,data.frame(barcode=character()),annotation)
  testthat::expect_identical(labels$MSH2_marker_group,c(rep('Other pre-activated Vδ1',4),NA_character_,NA_character_))
  testthat::expect_identical(labels$unknown_TRD,c(FALSE,FALSE,FALSE,FALSE,TRUE,FALSE))
})

testthat::test_that('MSH2 UMAP names unknown recovery without assigning it to analysis groups', {
  testthat::skip_if_not_installed('SeuratObject')
  scope <- new.env(parent=globalenv())
  load_test_downstream_functions('11_MSH2',envir=scope)
  scope$msh2_same_sample_name <- 'MSH2_3'
  scope$marker_levels <- c('Naive','Control','Non-Marker','Marker','Effector')
  scope$marker_colors <- setNames(c('#009E73','grey75','#756BB1','#D62728','#0072B2'),scope$marker_levels)
  scope$theme_umap_arrows <- ggplot2::theme_void
  scope$coord_fixed <- ggplot2::coord_fixed
  scope$NoAxes <- ggplot2::theme_void
  scope$labs <- ggplot2::labs
  object <- SeuratObject::CreateSeuratObject(counts=Matrix::Matrix(matrix(1,2,3,
    dimnames=list(c('G1','G2'),letters[1:3])),sparse=TRUE))
  object$sample_name <- c('MSH2_3','AB3_1','MSH2_3')
  object$MSH2_marker_group <- factor(c(NA,'Control','Marker'),levels=scope$marker_levels)
  seen <- NULL
  scope$DimPlot2 <- function(seurat_obj,group.by,cols,...) {
    seen <<- as.character(seurat_obj[[group.by]][,1])
    ggplot2::ggplot(data.frame(x=1:3,y=1:3,label=seen),ggplot2::aes(x,y,color=label))+
      ggplot2::geom_point()+ggplot2::scale_color_manual(values=cols)
  }
  plot <- scope$plot_marker_group_umap(object)
  testthat::expect_identical(seen,c('No TRD MSH2_3','Control','Marker'))
  testthat::expect_true(is.na(object$MSH2_marker_group[1]))
  testthat::expect_false(anyNA(ggplot2::ggplot_build(plot)$data[[1]]$colour))
})
