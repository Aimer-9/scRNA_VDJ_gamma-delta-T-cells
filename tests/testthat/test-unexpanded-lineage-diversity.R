unexpanded_lineage_fixture <- function() {
  sizes <- data.frame(sample_name=rep(c('Unexpanded_4','Unexpanded_5','Unexpanded_7'),each=2),
    lineage=rep(c('Vd1','Vd2'),3),n=c(4,6,3,5,1,4),stringsAsFactors=FALSE)
  metadata <- annotations <- list()
  for(i in seq_len(nrow(sizes))) {
    row <- sizes[i,];barcodes <- paste0('stratum',i,'_cell',seq_len(row$n))
    metadata[[i]] <- data.frame(barcode=barcodes,sample_name=row$sample_name,group='Unexpanded',
      cell_type=if(row$lineage=='Vd1') 'Naive Vd1' else 'Memory Vd2',row.names=barcodes)
    delta <- data.frame(barcode=barcodes,sample_name=row$sample_name,group='Unexpanded',chain='TRD',
      cdr3=if(row$lineage=='Vd1') paste0('D',seq_len(row$n)) else rep(c('X','Y'),length.out=row$n),
      productive='true',v_gene=if(row$lineage=='Vd1') 'TRDV1' else 'TRDV2*01',stringsAsFactors=FALSE)
    gamma <- delta;gamma$chain <- 'TRG';gamma$v_gene <- 'TRGV9';gamma$cdr3 <- paste0('G',seq_len(row$n))
    if(row$sample_name=='Unexpanded_5' && row$lineage=='Vd1') gamma <- gamma[1,,drop=FALSE]
    annotations[[i]] <- rbind(delta,gamma)
  }
  list(metadata=do.call(rbind,metadata),annotation=do.call(rbind,annotations))
}

testthat::test_that('Unexpanded comparison uses VDJ lineages and matched common depths', {
  scope <- new.env(parent=globalenv());load_test_downstream_functions('06_CDR3stat',envir=scope)
  fixture <- unexpanded_lineage_fixture()
  set.seed(777);previous <- .Random.seed
  result <- scope$compare_unexpanded_lineage_diversity(fixture$annotation,fixture$metadata,
    seed=1234,repeats=5,min_cells=2)
  testthat::expect_identical(.Random.seed,previous)
  testthat::expect_equal(result$depths$sampled_cells,c(3,4,4))
  testthat::expect_identical(result$depths$matched_samples,c(2L,1L,1L))
  testthat::expect_true(all(result$standardized$group=='Unexpanded'))
  testthat::expect_false(any(result$standardized$sample_name=='Unexpanded_7'))
  testthat::expect_false(any(result$standardized$sample_name=='Unexpanded_5' & result$standardized$chain=='TRG'))
  testthat::expect_equal(nrow(result$paired_differences),12L)
  data <- result$standardized
  testthat::expect_equal(data$median[data$sample_name=='Unexpanded_4' & data$lineage=='Vd1' & data$metric=='richness' & data$chain=='TRD'],3)
  testthat::expect_true(all(data$median[data$lineage=='Vd2' & data$metric=='richness' & data$chain=='TRD']<=2))
  again <- scope$compare_unexpanded_lineage_diversity(fixture$annotation,fixture$metadata,
    seed=1234,repeats=5,min_cells=2)
  testthat::expect_identical(result$standardized,again$standardized)
})

testthat::test_that('Unexpanded comparison audits empty lineages and fixed-depth exclusions', {
  scope <- new.env(parent=globalenv());load_test_downstream_functions('06_CDR3stat',envir=scope)
  fixture <- unexpanded_lineage_fixture()
  fixed <- scope$compare_unexpanded_lineage_diversity(fixture$annotation,fixture$metadata,
    repeats=2,min_cells=2,depths=c(TRD=4L))
  testthat::expect_equal(fixed$depths$matched_samples[1],1L)
  testthat::expect_equal(fixed$depths$sampled_cells[1],4)
  fixture$annotation$v_gene[fixture$annotation$chain=='TRD'] <- 'TRDV1'
  empty <- scope$compare_unexpanded_lineage_diversity(fixture$annotation,fixture$metadata,
    repeats=2,min_cells=2)
  testthat::expect_equal(nrow(empty$standardized),0L)
  testthat::expect_true(any(empty$eligibility$lineage=='Vd2' & empty$eligibility$unique_cells==0))
  testthat::expect_error(scope$compare_unexpanded_lineage_diversity(fixture$annotation,fixture$metadata,
    depths=c(TRD=0)),'positive named')
})


testthat::test_that('VDJ lineages ignore cell-type labels and exclude dual calls and unrecovered cells', {
  scope <- new.env(parent=globalenv());load_test_downstream_functions('06_CDR3stat',envir=scope)
  fixture <- unexpanded_lineage_fixture()
  fixture$metadata$cell_type <- 'Incorrect annotation on purpose'
  base <- scope$compare_unexpanded_lineage_diversity(fixture$annotation,fixture$metadata,repeats=2,min_cells=2)
  sample <- fixture$metadata$sample_name[1]
  extra_meta <- data.frame(barcode=c('dual','no_call','other_v'),sample_name=sample,group='Unexpanded',
    cell_type='Naive Vd1',row.names=c('dual','no_call','other_v'))
  metadata <- rbind(fixture$metadata,extra_meta)
  extra <- fixture$annotation[rep(1,4),]
  extra$barcode <- c('dual','dual','dual','other_v')
  extra$chain <- c('TRD','TRD','TRG','TRD')
  extra$v_gene <- c('TRDV1','TRDV2','TRGV9','TRDV10')
  extra$cdr3 <- c('D1','D2','G1','D10')
  annotation <- rbind(fixture$annotation,extra)
  # A nonproductive opposite-lineage call must not exclude a valid Vd1 cell.
  false_call <- fixture$annotation[1,];false_call$v_gene <- 'TRDV2';false_call$productive <- 'false'
  annotation <- rbind(annotation,false_call)
  result <- scope$compare_unexpanded_lineage_diversity(annotation,metadata,repeats=2,min_cells=2)
  testthat::expect_identical(result$standardized,base$standardized)
  testthat::expect_equal(result$membership$lineage[result$membership$barcode=='dual'],'Both')
  testthat::expect_false(any(result$membership$included_lineage[result$membership$barcode %in% c('dual','no_call','other_v')]))
  testthat::expect_match(result$membership$exclusion_reason[result$membership$barcode=='dual'],'Both productive')
  testthat::expect_true(all(result$eligibility$classification_basis=='Productive TRDV1-only/TRDV2-only contigs; dual calls excluded'))
  without_celltypes <- metadata[,names(metadata)!='cell_type']
  testthat::expect_equal(scope$prepare_vdj_lineages(annotation,without_celltypes,'Unexpanded')$cell_sets,
    scope$prepare_vdj_lineages(annotation,metadata,'Unexpanded')$cell_sets)
})
