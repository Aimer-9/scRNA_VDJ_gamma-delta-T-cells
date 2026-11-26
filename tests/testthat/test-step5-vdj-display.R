testthat::test_that('VDJ segment display labels preserve identities and suffixes', {
  scope <- new.env(parent=globalenv())
  load_test_downstream_functions('05_VDJgene',envir=scope)
  genes <- c('TRDV1','TRDJ2','TRDC','TRGV9','TRGJ1','TRGJP1','TRGC1',
    'TRAV1-2','TRBV6-5','TRAV14/DV4','TRGC2*01','CD3D',NA_character_)
  testthat::expect_identical(scope$format_vdj_segment_labels(genes),
    c('Vδ1','Jδ2','Cδ','Vγ9','Jγ1','JγP1','Cγ1',
      'Vα1-2','Vβ6-5','Vα14/Vδ4','Cγ2*01','CD3D',NA_character_))
  testthat::expect_identical(genes[1],'TRDV1')
})

testthat::test_that('gene-usage plots have compact labels and larger, tighter bubbles', {
  scope <- new.env(parent=globalenv())
  load_test_downstream_functions('05_VDJgene',envir=scope)
  scope$vdj_gene_point_size_range <- c(2,20)
  scope$vdj_gene_dodge_width <- .5
  scope$vdj_gene_axis_padding <- .8
  vj <- expand.grid(v_gene=c('TRDV1','TRDV2','TRDV3'),j_gene=c('TRDJ1','TRDJ2'),
    group=c('AB3','PAN'),stringsAsFactors=FALSE)
  vj$chain <- 'TRD';vj$per <- rep(c(25,50,75,100),3)
  plot <- scope$plot_vj_gene_distribution(vj,'TRD','δ V–J gene distribution')
  built <- ggplot2::ggplot_build(plot)
  testthat::expect_setequal(built$layout$panel_params[[1]]$x$get_labels(),c('Vδ1','Vδ2','Vδ3'))
  testthat::expect_setequal(built$layout$panel_params[[1]]$y$get_labels(),c('Jδ1','Jδ2'))
  testthat::expect_gt(max(built$data[[1]]$size),15)
  testthat::expect_equal(plot$layers[[1]]$position$width,.5)
  testthat::expect_setequal(plot$data$v_gene,vj$v_gene)
  testthat::expect_equal(sort(plot$data$per),sort(vj$per))
  jc <- data.frame(chain='TRG',group=rep(c('AB3','PAN'),each=2),
    j_gene=rep(c('TRGJ1','TRGJP1'),2),c_gene=c('TRGC1','TRGC2','TRGC1','TRGC2'),per=c(75,25,60,40))
  plot_jc <- scope$plot_trg_jc_gene_distribution(jc)
  built_jc <- ggplot2::ggplot_build(plot_jc)
  testthat::expect_setequal(built_jc$layout$panel_params[[1]]$x$get_labels(),c('Jγ1','JγP1'))
  testthat::expect_setequal(built_jc$layout$panel_params[[1]]$y$get_labels(),c('Cγ1','Cγ2'))
  out <- tempfile();dir.create(out)
  ggplot2::ggsave(file.path(out,'vj.pdf'),plot,width=8,height=5,device=grDevices::cairo_pdf)
  ggplot2::ggsave(file.path(out,'jc.pdf'),plot_jc,width=8,height=4.5,device=grDevices::cairo_pdf)
  testthat::expect_gt(min(file.info(list.files(out,full.names=TRUE))$size),0)
})

testthat::test_that('TRGC violin facets use compact constant-segment labels', {
  testthat::skip_if_not_installed('Seurat')
  testthat::skip_if_not_installed('SeuratExtend')
  scope <- new.env(parent=globalenv())
  load_test_downstream_functions('05_VDJgene',envir=scope)
  scope$trgc_expression_groups <- c('AB3','PAN')
  set.seed(1234)
  counts <- matrix(rpois(5*40,3),5,40,dimnames=list(c('TRGC1','TRGC2','GENE1','GENE2','GENE3'),paste0('cell',1:40)))
  object <- Seurat::NormalizeData(SeuratObject::CreateSeuratObject(Matrix::Matrix(counts,sparse=TRUE)),verbose=FALSE)
  object$group <- rep(c('AB3','PAN'),each=20)
  plot <- suppressWarnings(scope$plot_trgc_expression(object))
  labels <- plot$facet$params$labeller(data.frame(feature=c('TRGC1','TRGC2')))
  testthat::expect_identical(as.character(labels$feature),c('Cγ1','Cγ2'))
  path <- tempfile(fileext='.pdf')
  suppressWarnings(ggplot2::ggsave(path,plot,width=8,height=6,device=grDevices::cairo_pdf))
  testthat::expect_gt(file.info(path)$size,0)
})
