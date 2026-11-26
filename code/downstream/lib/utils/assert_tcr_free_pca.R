assert_tcr_free_pca <- function(seurat_obj, reduction = "pca") {
  genes <- rownames(SeuratObject::Loadings(seurat_obj[[reduction]]))
  if (length(tcr_genes_in_features(genes))) {
    stop("Existing PCA contains excluded TCR features. Rebuild upstream PCA with ", tcr_feature_policy$version)
  }
  invisible(TRUE)
}
