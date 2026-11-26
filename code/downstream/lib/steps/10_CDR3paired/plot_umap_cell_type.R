plot_umap_cell_type <- function(seurat_obj) {
  umap_plot <- DimPlot2(seurat_obj,
    group.by = "cell_type",
    theme = NoAxes(),
    label = FALSE,
    box = FALSE,
    label.color = "black",
    repel = FALSE,
    cols = color_celltype
  )
  add_fixed_umap_coordinates(umap_plot)
}
