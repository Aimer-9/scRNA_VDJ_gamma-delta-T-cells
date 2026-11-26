# Diagnostic helpers rebuild missing embeddings/cluster columns before plotting.
# Markers support manual review; the actual removals below match cluster IDs.
ensure_unintegrated_plot_inputs <- function(seurat_obj, required_cluster_column = NULL, label = "Seurat object") {
  reduction_names <- names(seurat_obj@reductions)
  if (is.null(reduction_names)) {
    reduction_names <- character()
  }
  required_cluster_columns <- unique(c(
    paste0("RNA_snn_res.", format(cluster_resolutions, trim = TRUE, scientific = FALSE)),
    required_cluster_column
  ))
  required_cluster_columns <- required_cluster_columns[!is.na(required_cluster_columns)]
  missing_umap <- !in_character_set("umap.unintegrated", reduction_names)
  missing_cluster <- !all(in_character_set(required_cluster_columns, colnames(seurat_obj@meta.data)))
  if (missing_umap || missing_cluster) {
    message(
      "[PLOT] Recomputing unintegrated PCA/UMAP/clusters for ", label,
      " because required plot inputs are missing."
    )
    seurat_obj <- rerun_unintegrated_clustering(seurat_obj, stage = paste0("step3_diagnostic_", label))
  }
  seurat_obj
}
