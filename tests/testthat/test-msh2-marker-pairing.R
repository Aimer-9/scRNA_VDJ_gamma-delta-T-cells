marker_pairing_fixture <- function() {
  rows <- list()
  add <- function(barcode,chain,cdr3,productive=TRUE) {
    rows[[length(rows)+1L]] <<- data.frame(barcode=barcode,chain=chain,cdr3=cdr3,productive=productive)
  }
  for(i in 1:7) add(paste0('m',i),'TRD','TARGET')
  add('m1','TRG','G1');add('m1','TRG','G1');add('m2','TRG','G1');add('m3','TRG','G2')
  add('m5','TRG','G2');add('m5','TRG','G3')
  add('m6','TRD','OTHER');add('m6','TRG','G4')
  add('m7','TRG','G5',FALSE)
  add('z1','TRD','OTHER');add('z1','TRG','G9')
  add('outside','TRD','TARGET');add('outside','TRG','G10')
  list(annotation=do.call(rbind,rows),metadata=data.frame(barcode=c(paste0('m',1:7),'z1'),
    sample_name=c(rep('MSH2_3',7),'ZOL_6'),group=c(rep('MSH2',7),'ZOL')))
}

testthat::test_that('marker pairing separates cell abundance from distinct unambiguous sequence pairs', {
  scope <- new.env(parent=globalenv())
  load_test_downstream_functions('11_MSH2',envir=scope)
  fixture <- marker_pairing_fixture()
  result <- scope$summarise_marker_pairing_counts(fixture$annotation,fixture$metadata,'TARGET')
  testthat::expect_equal(nrow(result$summary),1)
  testthat::expect_identical(result$summary$CDR3d,'TARGET')
  testthat::expect_equal(result$summary$cells_with_CDR3d,7)
  testthat::expect_equal(result$summary$distinct_CDR3g_d_pairs,2)
  testthat::expect_equal(result$summary$single_pair_cells,3)
  testthat::expect_equal(result$summary$ambiguous_pair_cells,2)
  testthat::expect_equal(result$summary$no_gamma_cells,2)
  testthat::expect_equal(result$pairs$cells_with_pair,c(2,1))
  testthat::expect_equal(result$pairs$percent_of_marker_cells,100*c(2,1)/7)
  testthat::expect_equal(sum(result$pairs$percent_of_single_pair_cells),100)
  testthat::expect_equal(nrow(result$pair_cells),3)
  testthat::expect_true(all(result$membership$CDR3d=='TARGET'))
  # All marker-positive cells are accounted for without inventing gamma–delta combinations.
  testthat::expect_equal(result$summary$cells_with_CDR3d,
    result$summary$single_pair_cells+result$summary$ambiguous_pair_cells+result$summary$no_gamma_cells)
})

testthat::test_that('an absent marker retains a zero summary and an empty partner plot', {
  scope <- new.env(parent=globalenv())
  load_test_downstream_functions('11_MSH2',envir=scope)
  fixture <- marker_pairing_fixture()
  result <- scope$summarise_marker_pairing_counts(fixture$annotation,fixture$metadata,'ABSENT')
  testthat::expect_equal(result$summary$cells_with_CDR3d,0)
  testthat::expect_equal(result$summary$distinct_CDR3g_d_pairs,0)
  testthat::expect_equal(nrow(result$pairs),0)
  testthat::expect_s3_class(scope$plot_marker_pairing_counts(result,'ABSENT'),'patchwork')
})
