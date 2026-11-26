cdr3_length_celltype_fixture <- function() {
  cells <- data.frame(barcode=paste0('b',1:8),sample_name=rep(c('Unexpanded_4','Blank_3'),each=4),
    group=rep(c('Unexpanded','Blank'),each=4),cell_type=rep(c('Naive Vd1','Naive Vd1','Memory Vd2','Memory Vd2'),2),stringsAsFactors=FALSE)
  delta <- cells;delta$chain <- 'TRD';delta$v_gene <- ifelse(delta$cell_type=='Naive Vd1','TRDV1','TRDV2')
  delta$cdr3 <- strrep('A',16);delta$productive <- 'true';delta$contig_id <- paste0('d',1:8)
  gamma <- delta;gamma$chain <- 'TRG';gamma$v_gene <- 'TRGV9';gamma$contig_id <- paste0('g',1:8)
  gamma$cdr3 <- vapply(c(13,13,13,16,13,16,16,16),function(n) strrep('A',n),character(1))
  rbind(delta,gamma)
}

testthat::test_that('cell-type CDR3 lengths use pooled productive-contig denominators', {
  scope <- new.env(parent=asNamespace('dplyr'))
  load_test_downstream_functions('06_CDR3stat',envir=scope)
  annotation <- cdr3_length_celltype_fixture()
  result <- scope$summarise_cdr3_lengths(annotation,group_column='cell_type')
  trg <- result[result$chain=='TRG',]
  testthat::expect_equal(sum(trg$n),8L)
  testthat::expect_equal(trg$prop[trg$cell_type=='Naive Vd1' & trg$cdr3_length==13],75)
  testthat::expect_equal(trg$prop[trg$cell_type=='Memory Vd2' & trg$cdr3_length==13],25)
  testthat::expect_true(all(trg$total_contigs==4L))
  testthat::expect_setequal(trg$trd_type,c('Vd1','Vd2'))
  sample <- scope$summarise_cdr3_lengths(annotation)
  testthat::expect_true(all(c('sample_name','group') %in% names(sample)))
  testthat::expect_equal(sum(sample$n),16L)
  testthat::expect_error(scope$summarise_cdr3_lengths(annotation,'unknown'),'arg')
})


testthat::test_that('cell-type facets require matching delta calls and count only their own V-gene contigs', {
  scope <- new.env(parent=asNamespace('dplyr'))
  load_test_downstream_functions('06_CDR3stat',envir=scope)
  annotation <- cdr3_length_celltype_fixture()
  # A Vd1-labelled cell with only a TRDV2 call cannot enter either cell-type facet.
  annotation$v_gene[annotation$barcode=='b1' & annotation$chain=='TRD'] <- 'TRDV2'
  # Retain b2 as Vd1, but do not include its additional TRDV3 contig in delta lengths.
  extra <- annotation[annotation$barcode=='b2' & annotation$chain=='TRD',]
  extra$v_gene <- 'TRDV3';extra$contig_id <- 'extra_d3';extra$cdr3 <- strrep('A',25)
  annotation <- rbind(annotation,extra)
  result <- scope$summarise_cdr3_lengths(annotation,'cell_type')
  testthat::expect_true(all(grepl('Vd1',result$cell_type[result$trd_type=='Vd1'])))
  testthat::expect_true(all(grepl('Vd2',result$cell_type[result$trd_type=='Vd2'])))
  trg <- result[result$chain=='TRG' & result$cell_type=='Naive Vd1',]
  testthat::expect_equal(sum(trg$n),3L)
  testthat::expect_equal(trg$prop[trg$cdr3_length==13],200/3)
  testthat::expect_false(any(result$cdr3_length==25))
  testthat::expect_equal(sum(result$n[result$chain=='TRD']),7L)
  # Sample-level output retains its earlier receptor-defined behavior.
  testthat::expect_equal(sum(scope$summarise_cdr3_lengths(annotation)$n),17L)
  both <- annotation[annotation$barcode=='b5' & annotation$chain=='TRD',]
  both$v_gene <- 'TRDV2';both$contig_id <- 'extra_dual'
  result_dual <- scope$summarise_cdr3_lengths(rbind(annotation,both),'cell_type')
  testthat::expect_equal(sum(result_dual$n[result_dual$chain=='TRG' & result_dual$cell_type=='Naive Vd1']),2L)
})
