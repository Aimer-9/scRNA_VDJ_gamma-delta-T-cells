# Export a labeled UMAP for each configured diagnostic clustering resolution.
save_cluster_umaps <- function(seurat_obj, prefix) {
  for (column in diagnostic_cluster_columns) {
    plot <- make_umap_plot(seurat_obj, column, label = FALSE)
    suffix <- gsub(".", "_", sub("RNA_snn_res.", "", column, fixed = TRUE), fixed = TRUE)
    save_plot(plot, paste0(prefix, "_umap_cluster_res_", suffix), 8, 6,
      overwrite = force_cluster_filtering_plot)
  }
}
