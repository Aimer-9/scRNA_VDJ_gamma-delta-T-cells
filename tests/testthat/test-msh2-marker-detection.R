marker_detection_fixture <- function() {
  metadata <- data.frame(barcode=c(paste0('B',1:4),paste0('M',1:5),'Z1','P1'),
    sample_name=c(rep('Blank_3',4),rep('MSH2_3',5),'ZOL_6','PAN_1'),
    group=c(rep('Blank',4),rep('MSH2',5),'ZOL','PAN'))
  annotation <- data.frame(barcode=c('B1','B2','B3','M1','M1','M1','M2','M3','X1','Z1'),
    sample_name=c(rep('Blank_3',3),rep('MSH2_3',6),'ZOL_6'),
    chain=c('TRD','TRD','TRG',rep('TRD',7)),
    cdr3=c('OTHER',rep('TARGET',6),'OTHER','TARGET','OTHER'),
    productive=c(TRUE,FALSE,rep(TRUE,8)),
    contig_id=c('b1','b2','b3','m1a','m1b','m1a','m2','m3','x1','z1'))
  list(annotation=annotation,metadata=metadata)
}

testthat::test_that('marker detection retains zeros and counts unique cells with productive TRD', {
  scope <- new.env(parent=globalenv())
  load_test_downstream_functions('11_MSH2',envir=scope)
  fixture <- marker_detection_fixture()
  result <- scope$summarise_marker_cdr3_by_sample(fixture$annotation,fixture$metadata,'TARGET')
  testthat::expect_identical(result$sample_name,c('Blank_3','ZOL_6','PAN_1','MSH2_3'))
  testthat::expect_equal(result$marker_cells,c(0,0,0,2))
  testthat::expect_equal(result$productive_TRD_cells,c(1,1,0,3))
  testthat::expect_equal(result$total_annotated_cells,c(4,1,1,5))
  testthat::expect_equal(result$marker_TRD_contigs,c(0,0,0,3))
  testthat::expect_equal(result$productive_TRD_contigs,c(1,1,0,4))
  testthat::expect_equal(result$percent_marker_of_productive_TRD_cells,c(0,0,NA,200/3))
  testthat::expect_identical(result$detection_status,c('Not detected','Not detected','No productive TRD recovered','Detected'))
  # An observed positive in another culture must be reported, never forced to zero.
  extra <- fixture$annotation[4,,drop=FALSE];extra$barcode <- 'Z1';extra$sample_name <- 'ZOL_6';extra$contig_id <- 'z2'
  changed <- scope$summarise_marker_cdr3_by_sample(rbind(fixture$annotation,extra),fixture$metadata,'TARGET')
  testthat::expect_equal(changed$marker_cells[changed$sample_name=='ZOL_6'],1)
})

testthat::test_that('marker detection figure states its denominator and highlights the PBMC pair', {
  scope <- new.env(parent=globalenv())
  load_test_downstream_functions('11_MSH2',envir=scope)
  fixture <- marker_detection_fixture()
  data <- scope$summarise_marker_cdr3_by_sample(fixture$annotation,fixture$metadata,'TARGET')
  prepared <- scope$prepare_marker_cdr3_detection_panels(fixture$annotation,fixture$metadata,'TARGET',
    c('Blank_3','ZOL_6','PAN_1','MSH2_3'))
  plot <- scope$plot_marker_cdr3_sample_barplot(prepared$data,'MSH2_3','Blank_3')
  built <- ggplot2::ggplot_build(plot)
  testthat::expect_identical(rev(built$layout$panel_params[[1]]$y$get_labels()),
    c('Blank_3 *','ZOL_6','PAN_1','MSH2_3 *'))
  testthat::expect_true('0 / 1 (0.00%)' %in% plot$data$label)
  testthat::expect_true('No productive TRD recovered' %in% plot$data$label)
  testthat::expect_equal(nrow(built$layout$layout),2)
  testthat::expect_match(plot$labels$caption,'respective productive chain',fixed=TRUE)
  testthat::expect_match(plot$labels$caption,'same PBMC collection',fixed=TRUE)
})

testthat::test_that('focused detection uses the dominant single-pair gamma and its own per-sample denominator', {
  scope <- new.env(parent=globalenv())
  load_test_downstream_functions('11_MSH2',envir=scope)
  metadata <- data.frame(barcode=c('B1','B2','A1','P1','M1','M2','M3','M4','Z1'),
    sample_name=c('Blank_3','Blank_3','AB3_3','PAN_3',rep('MSH2_3',4),'ZOL_6'),
    group=c('Blank','Blank','AB3','PAN',rep('MSH2',4),'ZOL'))
  annotation <- data.frame(barcode=c(metadata$barcode,'B1','A1','P1','M1','M2','M3','M4','M4','Z1'),
    chain=c(rep('TRD',9),rep('TRG',9)),
    cdr3=c(rep('OTHER',4),rep('TARGET',4),'OTHER','G1','G1','G2','G1','G1','G2','G2','G3','G1'),
    productive=TRUE)
  samples <- c('Blank_3','AB3_3','PAN_3','MSH2_3')
  result <- scope$prepare_marker_cdr3_detection_panels(annotation,metadata,'TARGET',samples)
  testthat::expect_identical(result$dominant_gamma$CDR3g,'G1')
  testthat::expect_equal(result$dominant_gamma$cells_with_pair,2)
  testthat::expect_setequal(result$data$sample_name,samples)
  testthat::expect_equal(nrow(result$data),8)
  gamma <- result$data[result$data$chain=='TRG',]
  gamma <- gamma[match(samples,gamma$sample_name),]
  testthat::expect_equal(gamma$target_cells,c(1,1,0,2))
  testthat::expect_equal(gamma$productive_chain_cells,c(1,1,1,4))
  testthat::expect_equal(gamma$percent,c(100,100,0,50))
  delta <- result$data[result$data$chain=='TRD',]
  delta <- delta[match(samples,delta$sample_name),]
  testthat::expect_equal(delta$target_cells,c(0,0,0,4))
  testthat::expect_equal(delta$productive_chain_cells,c(2,1,1,4))
  # The complete delta CSV source retains samples outside the focused figure.
  testthat::expect_true('ZOL_6' %in% result$delta_all_samples$sample_name)
  plot <- scope$plot_marker_cdr3_sample_barplot(result$data,'MSH2_3','Blank_3')
  testthat::expect_equal(nrow(ggplot2::ggplot_build(plot)$layout$layout),2)
  unavailable <- scope$prepare_marker_cdr3_detection_panels(annotation,metadata,'TARGET',c(samples,'Missing_1'))$data
  testthat::expect_true(all(is.na(unavailable$target_cells[unavailable$sample_name=='Missing_1'])))
})
