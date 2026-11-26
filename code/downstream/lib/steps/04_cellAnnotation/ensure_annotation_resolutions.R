# Add diagnostic clusterings without replacing existing resolution labels or
# cell-type identities. The step-3 PCA/UMAP remain the annotation embedding.
ensure_annotation_resolutions <- function(seurat_obj, resolutions, dims, seed, checkpoint = NULL) {
  columns <- paste0("RNA_snn_res.", format(resolutions, trim = TRUE, scientific = FALSE))
  missing <- !columns %in% colnames(seurat_obj@meta.data)
  if (!any(missing)) return(seurat_obj)
  assert_tcr_free_pca(seurat_obj)
  original_idents <- SeuratObject::Idents(seurat_obj)
  original_clusters <- seurat_obj@meta.data$seurat_clusters
  if (!"RNA_snn" %in% names(seurat_obj@graphs)) {
    seurat_obj <- Seurat::FindNeighbors(seurat_obj, reduction = "pca", dims = dims,
      graph.name = c("RNA_nn", "RNA_snn"), verbose = FALSE)
  }
  for (resolution in resolutions[missing]) {
    seurat_obj <- Seurat::FindClusters(seurat_obj, graph.name = "RNA_snn",
      resolution = resolution, random.seed = seed, verbose = FALSE)
  }
  SeuratObject::Idents(seurat_obj) <- original_idents
  if (!is.null(original_clusters)) seurat_obj@meta.data$seurat_clusters <- original_clusters
  if (!is.null(checkpoint)) saveRDS(seurat_obj, checkpoint)
  seurat_obj
}
