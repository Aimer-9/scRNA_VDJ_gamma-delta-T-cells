plot_retained_pairwise_marker_dotplot <- function(seurat_obj) {
    cell_types <- unique(unlist(get_present_comparisons(seurat_obj, retained_pairwise_comparisons)))
    plot_obj <- subset(seurat_obj, cells = rownames(seurat_obj@meta.data)[as.character(seurat_obj$cell_type) %in%
        cell_types])
    genes <- present_genes(plot_obj, retained_marker_genes)
    if (!length(genes))
        return(plot_empty("No marker genes available in object"))
    style_retained_marker_dotplot(SeuratExtend::DotPlot2(plot_obj, features = genes, group.by = "cell_type",
        show_grid = FALSE, flip = TRUE))
}
