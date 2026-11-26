testthat::test_that('paired sharing counts cells and excludes ambiguous or incomplete receptors', {
  scope <- new.env(parent=globalenv())
  load_test_downstream_functions('07_CDR3betweenSamples',envir=scope)
  metadata <- data.frame(sample_name=c('U','U','A','A','Z'),group=c('Unexpanded','Unexpanded','AB3','AB3','ZOL'),
    row.names=paste0('b',1:5))
  annotation <- data.frame(barcode=c('b1','b1','b1','b2','b2','b3','b3','b4','b4','b4','outside'),
    sample_name=c(rep('U',5),rep('A',5),'U'),group=c(rep('Unexpanded',5),rep('AB3',5),'Unexpanded'),
    chain=c('TRD','TRD','TRG','TRD','TRG','TRD','TRG','TRD','TRD','TRG','TRD'),
    cdr3=c('D','D','G','D2','G2','D','G','D3','D4','G4','OUTSIDE'),productive='true')
  annotation$v_gene <- ifelse(annotation$chain=='TRG','TRGV9',
    ifelse(annotation$cdr3=='D2','TRDV2*01',ifelse(annotation$cdr3=='D4','TRDV2','TRDV1')))
  result <- scope$prepare_paired_clonotypes(annotation,metadata)
  testthat::expect_identical(result$pairs$barcode,c('b1','b2','b3'))
  testthat::expect_equal(result$audit$pairing_status[4],'Multiple productive CDR3 sequences')
  testthat::expect_equal(result$audit$pairing_status[5],'Missing productive chain')
  testthat::expect_equal(nrow(result$audit),5L)
  testthat::expect_identical(result$pairs$lineage,c('Vd1','Vd2','Vd1'))
  testthat::expect_equal(result$audit$lineage[4],'Both')
  testthat::expect_error(scope$prepare_paired_clonotypes(transform(annotation,
    group=ifelse(barcode=='b1','PAN',group)),metadata),'disagree')
})

testthat::test_that('UpSet uses exact intersections and paired-cell frequency denominators', {
  testthat::skip_if_not_installed('dplyr')
  scope <- new.env(parent=asNamespace('dplyr'))
  load_test_downstream_functions('07_CDR3betweenSamples',envir=scope)
  prepared <- list(pairs=data.frame(barcode=paste0('b',1:5),sample_name=c('U','U','A','A','A'),
      group=c('Unexpanded','Unexpanded','AB3','AB3','AB3'),
      clonotype=c('D|G','X|Y','D|G','D|G','Q|R'),CDR3_delta=c('D','X','D','D','Q'),
      CDR3_gamma=c('G','Y','G','G','R')),
    audit=data.frame(sample_name=c('U','U','A','A','A','Z'),group=c('Unexpanded','Unexpanded','AB3','AB3','AB3','ZOL'),
      included_pair=c(rep(TRUE,5),FALSE),pairing_status=c(rep('Unambiguous pair',5),'Missing productive chain')))
  summary <- scope$summarise_paired_clonotypes(prepared)
  testthat::expect_equal(summary$totals$paired_cells[summary$totals$set=='Z'],0L)
  testthat::expect_equal(summary$counts$percent_paired_cells[summary$counts$set=='A' & summary$counts$clonotype=='D|G'],200/3)
  intersections <- scope$summarise_paired_intersections(summary,c('U','A','Z'))
  testthat::expect_equal(sum(intersections$clonotypes),3L)
  testthat::expect_equal(intersections$clonotypes[intersections$members=='U;A'],1L)
  empty <- scope$summarise_paired_intersections(list(membership=summary$membership[FALSE,]),c('U','A'))
  testthat::expect_equal(nrow(empty),0L)
})
