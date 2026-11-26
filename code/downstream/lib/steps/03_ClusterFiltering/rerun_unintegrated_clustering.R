# After each removal, reselect variable genes and rebuild PCA, UMAP and clusters
# on the retained cells. Exclude TCR genes from variable features/PCA while keeping
# their RNA expression available. Reuse the existing normalized RNA data.
rerun_unintegrated_clustering <- function(seurat_obj, stage) {
  seurat_obj <- join_assay_layers_if_needed(seurat_obj)
  seurat_obj <- FindVariableFeatures(seurat_obj)
  seurat_obj <- exclude_tcr_variable_features(seurat_obj, stage = stage, audit_dir = table_dir)
  seurat_obj <- ScaleData(seurat_obj, features = VariableFeatures(seurat_obj))
  seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(seurat_obj), print = FALSE, seed.use = downstream_seed)
  seurat_obj <- RunUMAP(seurat_obj,
    seed.use = downstream_seed,
    dims = cluster_dims,
    reduction = "pca",
    reduction.name = "umap.unintegrated"
  )
  run_resolution_clustering(seurat_obj)
}
