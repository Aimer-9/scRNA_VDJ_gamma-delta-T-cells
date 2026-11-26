# Highlight the two receptor-defined groups over all other Vd1 cells.
plot_marker_nonmarker_vd1_umap <- function(seurat_obj) {
  metadata <- seurat_obj@meta.data
  if (!all(c("cell_type", "MSH2_marker_group") %in% names(metadata)))
    stop("Marker/non-marker UMAP requires cell_type and MSH2_marker_group metadata")
  vd1_cells <- rownames(metadata)[grepl("Vd1", as.character(metadata$cell_type))]
  if (!length(vd1_cells)) return(plot_empty("No Vδ1 cells available"))
  if (length(vd1_cells) != ncol(seurat_obj)) seurat_obj <- subset(seurat_obj, cells = vd1_cells)
  labels <- as.character(seurat_obj$MSH2_marker_group)
  labels[!labels %in% c("Marker", "Non-Marker")] <- "Other Vδ1"
  seurat_obj$MSH2_marker_highlight <- factor(labels, levels = c("Other Vδ1", "Non-Marker", "Marker"))
  reduction <- if ("umap.unintegrated" %in% names(seurat_obj@reductions)) "umap.unintegrated" else "umap"
  plot <- suppressPackageStartupMessages(SeuratExtend::DimPlot2(seurat_obj,
    group.by = "MSH2_marker_highlight", reduction = reduction,
    cols = c(`Other Vδ1` = "#D3D3D3", marker_colors[c("Non-Marker", "Marker")]),
    load.cols = FALSE, label = FALSE, combine = FALSE, theme = Seurat::NoAxes(),
    order = c(discrete = TRUE, continuous = TRUE),
    shuffle = c(discrete = FALSE, continuous = FALSE)))[[1]]
  limits <- get_umap_coordinate_limits(seurat_obj, reduction = reduction)
  add_fixed_umap_coordinates(plot, xlim = limits$xlim, ylim = limits$ylim) +
    ggplot2::labs(title = "Marker and same-sample Non-Marker Vδ1 cells", color = NULL,
      caption = paste0("Non-Marker: ", msh2_same_sample_name, " Vδ1 cells with productive TRD lacking the marker sequence.\n",
        "Grey: all remaining Vδ1 cells, including cells with unresolved TRD recovery."))
}
