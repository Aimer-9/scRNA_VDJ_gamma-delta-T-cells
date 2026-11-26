make_umap_plot <- function(seurat_obj, group_by, cols = NULL, ncol = NULL, label = FALSE) {
    umap_plots <- SeuratExtend::DimPlot2(seurat_obj, group.by = group_by, reduction = "umap.unintegrated",
        theme = NoAxes(), label = label, box = FALSE, label.color = "black", repel = FALSE, cols = cols,
        ncol = ncol, combine = FALSE)
    limits <- get_umap_coordinate_limits(seurat_obj)
    umap_plots <- lapply(umap_plots, function(plot) {
        add_fixed_umap_coordinates(plot, xlim = limits$xlim, ylim = limits$ylim)
    })
    if (length(umap_plots) == 1L)
        return(umap_plots[[1]])
    patchwork::wrap_plots(plotlist = umap_plots, ncol = ncol)
}
