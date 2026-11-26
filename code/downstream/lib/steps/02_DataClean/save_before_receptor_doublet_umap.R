# Fit an independent embedding before either receptor rule. Use the same seed,
# dimensions and TCR feature exclusion policy as the final retained-cell view.
# Keep only compact reductions/metadata on disk; do not duplicate the RNA RDS.
save_before_receptor_doublet_umap <- function(seurat_obj, dims, seed, table_dir,
    rds_dir, save_plot, overwrite = FALSE) {
  score_limits <- range(seurat_obj$scDblFinder.score, finite = TRUE)
  seurat_obj <- Seurat::NormalizeData(seurat_obj, verbose = FALSE)
  seurat_obj <- Seurat::FindVariableFeatures(seurat_obj, verbose = FALSE)
  seurat_obj <- exclude_tcr_variable_features(seurat_obj,
    stage = "step2_before_receptor_filter", audit_dir = table_dir)
  seurat_obj <- Seurat::ScaleData(seurat_obj,
    features = SeuratObject::VariableFeatures(seurat_obj), verbose = FALSE)
  seurat_obj <- Seurat::RunPCA(seurat_obj,
    features = SeuratObject::VariableFeatures(seurat_obj), seed.use = seed, verbose = FALSE)
  seurat_obj <- Seurat::RunUMAP(seurat_obj, dims = dims, seed.use = seed,
    reduction = "pca", reduction.name = "umap.unintegrated", verbose = FALSE)
  plot <- make_doublet_umap(seurat_obj, "Before TRD/TRG receptor filtering", score_limits)
  save_plot(plot, "umap_doublet_before_TRD_TRG_filter", 12, 8,
    overwrite = overwrite, fit = FALSE)
  saveRDS(list(pca = seurat_obj[["pca"]], umap = seurat_obj[["umap.unintegrated"]],
    metadata = seurat_obj@meta.data, seed = seed, dims = dims,
    tcr_feature_exclusion = seurat_obj@misc$tcr_feature_exclusion[["step2_before_receptor_filter"]]),
    file.path(rds_dir, "2_DataClean_before_TRD_TRG_filter_reductions.rds"))
  invisible(score_limits)
}
