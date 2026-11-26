load_test_downstream_functions(NULL, envir = environment())

testthat::test_that("versioned TCR policy excludes receptor segments and constants only", {
  receptors <- c("TRAV1-2", "TRAV14/DV4", "TRAJ33", "TRAC", "TRBV6-5", "TRBV12-2P",
    "TRBD1", "TRBJ2-7", "TRBC1", "TRBC2", "TRDV1", "TRDV2", "TRDD2", "TRDJ1", "TRDC",
    "TRGV9", "TRGJ1", "TRGJP", "TRGJP1", "TRGJP2", "TRGC1", "TRGC2")
  others <- c("CD3D", "CD3E", "CD247", "TRAT1", "TRAF1", "TRIP10", "TREM1", "CCR7", "MSH2", "IGHV1-2")
  testthat::expect_equal(tcr_genes_in_features(c(receptors, others)), receptors)
  testthat::expect_equal(non_tcr_variable_features(c(receptors, others)), others)
  testthat::expect_equal(tcr_feature_policy$version, "human_tcr_features_v1.0.0")
  testthat::expect_equal(tcr_genes_in_features(c("Trdv1", "Trgc1", "Cd3d")), c("Trdv1", "Trgc1"))
  testthat::expect_error(tcr_genes_in_features(c("ENSG00000123456", "ENSG00000654321.1")), "gene symbols")
})
