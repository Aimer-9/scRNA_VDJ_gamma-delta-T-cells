save_all_seurat_2_filter_diagnostics <- function(seurat_obj) {
  seurat_obj <- ensure_unintegrated_plot_inputs(
    seurat_obj,
    required_cluster_column = first_filter_cluster_column,
    label = "all_seurat_2"
  )
  save_group_sample_umaps(seurat_obj, "all_seurat_2")
  save_cluster_umaps(seurat_obj, "all_seurat_2")
  save_cluster_marker_dotplot(seurat_obj,
    list(`T-cell reference` = t_cell_reference_markers,
      `B-cell markers` = b_cell_contamination_markers,
      `Plasma-cell markers` = plasma_cell_contamination_markers),
    first_filter_cluster_column, first_remove_clusters, "all_seurat_2", table_dir, save_plot,
    overwrite = force_cluster_filtering_plot)


  save_cluster_removal_plot(
    seurat_obj,
    first_filter_cluster_column,
    first_remove_clusters,
    paste("all_seurat_2 clusters", paste(first_remove_clusters, collapse = "/"), "selected for B-cell mixed-feature removal"),
    "all_seurat_2_removed_cluster_highlight"
  )

  save_marker_feature_plot(
    seurat_obj,
    b_cell_contamination_markers,
    paste("B-cell markers before removing all_seurat_2 clusters", paste(first_remove_clusters, collapse = "/")),
    "all_seurat_2_b_cell_marker_diagnostic",
    14,
    8,
    ncol = 4
  )
  save_marker_feature_plot(
    seurat_obj,
    plasma_cell_contamination_markers,
    paste("Plasma-cell markers before removing all_seurat_2 clusters", paste(first_remove_clusters, collapse = "/")),
    "all_seurat_2_plasma_marker_diagnostic",
    12,
    8,
    ncol = 3
  )
  invisible(seurat_obj)
}
