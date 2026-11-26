save_cluster_removal_plot <- function(seurat_obj, cluster_column, removed_clusters, title, filename) {
  # Highlight the exact cluster IDs being removed so the marker panels can be
  # interpreted together with cluster location on UMAP.
  cluster_values <- get_metadata_vector(seurat_obj, cluster_column)
  removed_label <- paste0("remove_", paste(removed_clusters, collapse = "_"))
  seurat_obj@meta.data$cluster_filter_status <- factor(
    ifelse(
      in_character_set(cluster_values, removed_clusters),
      removed_label,
      "kept"
    ),
    levels = c("kept", removed_label)
  )
  status_colors <- setNames(
    c("grey80", "#D62728"),
    c("kept", removed_label)
  )
  removal_plot <- SeuratExtend::DimPlot2(
    seurat_obj,
    group.by = "cluster_filter_status",
    reduction = "umap.unintegrated",
    theme = NoAxes(),
    label = FALSE,
    cols = status_colors,
    combine = FALSE
  )[[1]]
  umap_limits <- get_umap_coordinate_limits(seurat_obj)
  removal_plot <- add_fixed_umap_coordinates(
    removal_plot,
    xlim = umap_limits$xlim, ylim = umap_limits$ylim
  ) +
    labs(title = title, color = "Filter status")
  save_plot(removal_plot, filename, 8, 6, overwrite = force_cluster_filtering_plot)
  invisible(TRUE)
}
