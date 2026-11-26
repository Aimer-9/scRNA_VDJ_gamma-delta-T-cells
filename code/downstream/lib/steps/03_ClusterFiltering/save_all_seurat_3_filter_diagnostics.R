save_all_seurat_3_filter_diagnostics <- function(seurat_obj) {
  seurat_obj <- ensure_unintegrated_plot_inputs(
    seurat_obj,
    required_cluster_column = second_filter_cluster_column,
    label = "all_seurat_3"
  )
  save_group_sample_umaps(seurat_obj, "all_seurat_3")
  save_cluster_umaps(seurat_obj, "all_seurat_3")
  save_cluster_marker_dotplot(seurat_obj,
    c(list(`T-cell reference` = t_cell_reference_markers),
      myeloid_contamination_marker_sets, all_seurat_3_cluster10_contamination_marker_sets),
    second_filter_cluster_column, second_remove_clusters, "all_seurat_3", table_dir, save_plot,
    overwrite = force_cluster_filtering_plot)


  save_cluster_removal_plot(
    seurat_obj,
    second_filter_cluster_column,
    second_remove_clusters,
    paste("all_seurat_3 clusters", paste(second_remove_clusters, collapse = "/"), "selected for myeloid mixed-feature removal"),
    "all_seurat_3_removed_cluster_highlight"
  )

  purrr::iwalk(myeloid_contamination_marker_sets, function(features, marker_group) {
    save_marker_feature_plot(
      seurat_obj,
      features,
      paste(marker_group, paste("before removing all_seurat_3 clusters", paste(second_remove_clusters, collapse = "/"))),
      paste0("all_seurat_3_", str_replace_all(str_to_lower(marker_group), "[^a-z0-9]+", "_"), "_diagnostic"),
      10,
      6,
      ncol = 3
    )
  })
  purrr::iwalk(all_seurat_3_cluster10_contamination_marker_sets, function(features, marker_group) {
    save_marker_feature_plot(
      seurat_obj,
      features,
      paste(marker_group, paste("before removing all_seurat_3 clusters", paste(second_remove_clusters, collapse = "/"))),
      paste0("all_seurat_3_cluster10_", str_replace_all(str_to_lower(marker_group), "[^a-z0-9]+", "_"), "_diagnostic"),
      14,
      8,
      ncol = 4
    )
  })
  invisible(seurat_obj)
}
