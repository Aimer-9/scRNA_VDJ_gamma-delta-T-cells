plot_marker_group_umap <- function(seurat_obj) {
  reduction_name <- if ("umap.unintegrated" %in% names(seurat_obj@reductions)) {
    "umap.unintegrated"
  } else {
    "umap"
  }
  # Display unknown TRD recovery explicitly without treating it as a DE/control group.
  display_group <- as.character(seurat_obj$MSH2_marker_group)
  no_trd <- is.na(display_group) & as.character(seurat_obj$sample_name) %in% msh2_same_sample_name
  no_trd_label <- paste("No TRD", msh2_same_sample_name)
  display_group[no_trd] <- no_trd_label
  seurat_obj$MSH2_marker_group_display <- factor(display_group, levels = c(marker_levels, no_trd_label))
  umap_plot <- DimPlot2(seurat_obj,
    group.by = "MSH2_marker_group_display",
    reduction = reduction_name,
    cols = c(marker_colors, stats::setNames("#525252", no_trd_label)),
    theme = NoAxes(),
    label = FALSE,
    box = FALSE,
    label.color = "black",
    repel = FALSE
  )
  add_fixed_umap_coordinates(umap_plot) +
    labs(title = "Dominant MSH2 CDR3-bearing Vd1 cells relative to Vd1 states")
}
