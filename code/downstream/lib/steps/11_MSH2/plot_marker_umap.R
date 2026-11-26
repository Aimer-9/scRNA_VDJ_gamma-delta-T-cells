plot_marker_umap <- function(seurat_obj) {
  marker_cells <- rownames(seurat_obj@meta.data)[!is.na(seurat_obj$MSH2_marker_cdr3)]
  if (length(marker_cells) == 0) {
    return(NULL)
  }
  seurat_obj <- subset(seurat_obj, cells = marker_cells)
  reduction_name <- if ("umap.unintegrated" %in% names(seurat_obj@reductions)) {
    "umap.unintegrated"
  } else {
    "umap"
  }
  umap_plot <- DimPlot2(seurat_obj,
    group.by = "MSH2_marker_cdr3",
    reduction = reduction_name,
    cols = c("Control" = "grey75", "Non-Marker" = "#756BB1", "Marker" = "#D62728"),
    theme = NoAxes(),
    label = FALSE,
    box = FALSE,
    label.color = "black",
    repel = FALSE
  )
  add_fixed_umap_coordinates(umap_plot) +
    labs(title = "Dominant MSH2 CDR3 cells and Control and MSH2_3 Non-Marker Vδ1 cells")
}
