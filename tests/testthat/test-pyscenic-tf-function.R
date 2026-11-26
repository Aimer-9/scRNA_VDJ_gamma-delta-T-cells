four_tf_test_scope <- function() {
  scope <- new.env(parent=globalenv())
  load_test_downstream_functions('13_pySCENIC_visualization',envir=scope)
  scope$tibble <- tibble::tibble
  scope$`%>%` <- dplyr::`%>%`
  scope$filter <- dplyr::filter
  scope$arrange <- dplyr::arrange
  scope$desc <- dplyr::desc
  scope
}

four_tf_test_fixture <- function() {
  genes <- paste0('G',1:120);cells <- paste0('cell',1:48)
  set.seed(42)
  counts <- Matrix::Matrix(matrix(rpois(120*48,3),120,dimnames=list(genes,cells)),sparse=TRUE)
  object <- SeuratObject::CreateSeuratObject(counts)
  object$sample_name <- rep(paste0('sample',1:6),each=8)
  object$group <- rep(c('AB3','PAN'),each=24)
  object$cell_type <- 'Effector Vd1'
  object$S.Score <- rep(c(0,2,1,4,3,5),each=8)
  object$G2M.Score <- rep(c(1,0,3,2,5,4),each=8)
  tfs <- c('NFATC1','NR3C1','IRF1','TFDP1')
  regulons <- paste0(tfs,'(+)')
  auc <- matrix(runif(4*48),4,dimnames=list(regulons,cells))
  loom_path <- tempfile(fileext='.loom')
  file <- hdf5r::H5File$new(loom_path,'w');rows <- file$create_group('row_attrs');rows[['Gene']] <- genes
  membership <- data.frame(matrix(0L,120,4),check.names=FALSE);names(membership) <- regulons
  for(i in 1:4) membership[(i*5):(i*5+10),i] <- 1L
  rows[['Regulons']] <- membership;file$close_all()
  list(object=object,auc=auc,tfs=tfs,loom=loom_path,genes=genes,
    selection=data.frame(tf=tfs,regulon=regulons),
    sets=list(HALLMARK_FIRST=genes[1:25],HALLMARK_SECOND=genes[20:50],HALLMARK_THIRD=genes[70:100]))
}

testthat::test_that('TF enrichment uses the assayed background and a single BH family', {
  scope <- four_tf_test_scope()
  result <- scope$enrich_tf_function_targets(list(TF=c('TF','A','A','B','C','D','E','off_universe'),Missing=character()),
    LETTERS[1:20],list(Path1=LETTERS[1:4],Path2=LETTERS[10:15]),min_genes=2)
  testthat::expect_equal(result$n_targets[1],5)
  testthat::expect_equal(result$p_value[1],phyper(3,4,16,5,lower.tail=FALSE))
  testthat::expect_equal(result$fdr,p.adjust(result$p_value,'BH'))
  testthat::expect_true(all(is.na(result$p_value[result$tf=='Missing'])))
  testthat::expect_equal(result$overlapping_genes[1],'A;B;C;D')
})

testthat::test_that('sample-state summaries flag low counts and never weight by cell abundance', {
  scope <- four_tf_test_scope()
  auc <- matrix(c(1,3,5,7,9),1,dimnames=list('IRF1(+)',letters[1:5]))
  meta <- data.frame(sample_name=c('a','a','b','b','c'),group='PAN',cell_type='state',row.names=letters[1:5])
  selection <- data.frame(tf=c('IRF1','Absent'),regulon=c('IRF1(+)',NA_character_))
  result <- scope$summarise_tf_function_activity(auc,meta[5:1,],selection,min_cells=2)
  data <- result$activity[result$activity$tf=='IRF1',]
  testthat::expect_equal(data$mean_auc,c(2,6,9))
  testthat::expect_equal(data$included,c(TRUE,TRUE,FALSE))
  testthat::expect_equal(data$zscore[1:2],as.numeric(scale(c(2,6))))
  testthat::expect_true(is.na(data$zscore[3]))
  testthat::expect_true(all(is.na(result$activity$mean_auc[result$activity$tf=='Absent'])))
})

testthat::test_that('motif targets come from exact loom membership or explicit signed CSV fields', {
  testthat::skip_if_not_installed('hdf5r');testthat::skip_if_not_installed('SeuratObject')
  scope <- four_tf_test_scope();fixture <- four_tf_test_fixture()
  targets <- scope$read_tf_function_targets(fixture$loom,'absent.csv',fixture$selection)
  testthat::expect_equal(targets$targets$NFATC1,paste0('G',5:15))
  testthat::expect_true(all(targets$status$n_targets==11))
  testthat::expect_identical(targets$universe,fixture$genes)
  file <- hdf5r::H5File$new(fixture$loom,'r+');file[['row_attrs']]$link_delete('Regulons');file$close_all()
  csv <- tempfile(fileext='.csv')
  writeLines(c(',,Enrichment,Enrichment',',,Context,TargetGenes','TF,MotifID,,',
    "IRF1,motif,\"frozenset({'activating'})\",\"[('G1', 1.0), ('G2', 0.5)]\"",
    "IRF1,motif,\"frozenset({'repressing'})\",\"[('G3', 1.0)]\""),csv)
  targets <- scope$read_tf_function_targets(fixture$loom,csv,fixture$selection)
  testthat::expect_equal(targets$targets$IRF1,c('G1','G2'))
  testthat::expect_length(targets$targets$NFATC1,0)
  # Bare TF co-expression edges without an explicitly signed motif context are not targets.
  write.csv(data.frame(TF='IRF1',target='G99'),csv,row.names=FALSE)
  testthat::expect_true(all(lengths(scope$read_tf_function_targets(fixture$loom,csv,fixture$selection)$targets)==0))
})

testthat::test_that('four-TF analysis renders and scoring is deterministic with overlap sensitivity', {
  for(package in c('hdf5r','SeuratObject','SeuratExtend','matrixStats')) testthat::skip_if_not_installed(package)
  scope <- four_tf_test_scope();fixture <- four_tf_test_fixture()
  output <- tempfile();dir.create(output)
  config <- list(auc_loom=fixture$loom,regulons_csv='absent.csv',assay='RNA',table_dir=output,overwrite_plots=TRUE)
  scope$save_plot <- function(plot,name,width,height,...) {
    ggplot2::ggsave(file.path(output,paste0(name,'.pdf')),plot,width=width,height=height,device=grDevices::cairo_pdf)
  }
  set.seed(987);previous <- .Random.seed
  result <- scope$run_tf_function_comparison(fixture$auc,fixture$object,config,fixture$tfs,
    gene_sets=fixture$sets,min_cells=4,min_genes=3,chunk_cells=12,auc_fraction=.2)
  testthat::expect_identical(.Random.seed,previous)
  testthat::expect_equal(nrow(result$sample_activity),24)
  testthat::expect_true(all(result$associations$n_samples==6))
  testthat::expect_equal(nrow(result$associations),24)
  testthat::expect_length(list.files(output,pattern='csv$'),8)
  testthat::expect_true(length(list.files(output,pattern='pdf$'))>=4)
  program <- result$pathway_gene_status
  testthat::expect_equal(program$n_genes[program$pathway=='HALLMARK_FIRST' & program$tf %in% 'NFATC1'],14)
  testthat::expect_equal(program$n_genes[program$pathway=='HALLMARK_THIRD' & program$tf %in% 'NFATC1'],31)
  summaries <- scope$summarise_tf_function_activity(fixture$auc,fixture$object@meta.data,fixture$selection,4)
  targets <- scope$read_tf_function_targets(fixture$loom,'absent.csv',fixture$selection)$targets
  repeated <- scope$score_tf_function_pathways(SeuratObject::LayerData(fixture$object,layer='counts'),
    fixture$sets,targets,summaries,min_genes=3,chunk_cells=12,auc_fraction=.2)
  testthat::expect_identical(result$pathway_scores,repeated$scores)
  testthat::expect_identical(.Random.seed,previous)
  low_n <- scope$correlate_tf_function_pathways(result$sample_activity,result$pathway_scores,min_samples=7)
  testthat::expect_true(all(is.na(low_n$rho)))
  testthat::expect_true(all(low_n$status=='Too few sample summaries'))
})
