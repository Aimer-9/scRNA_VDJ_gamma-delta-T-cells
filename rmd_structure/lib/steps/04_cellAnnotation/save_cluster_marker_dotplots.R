# Apply the cell-type marker panels to every configured cluster resolution.
save_cluster_marker_dotplots <- function(seurat_obj, prefix) {
  for (column in cluster_dotplot_columns) {
    suffix <- gsub(".", "_", sub("RNA_snn_res.", "", column, fixed = TRUE), fixed = TRUE)
    save_cluster_marker_dotplot(seurat_obj, grouped_features, column, character(),
      paste0(prefix, "_marker_dotplot_res_", suffix), table_dir, save_plot,
      overwrite = force_cell_annotation_plot)
  }
  invisible(NULL)
}
