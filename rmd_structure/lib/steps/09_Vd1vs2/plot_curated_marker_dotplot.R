plot_curated_marker_dotplot <- function(seurat_obj) {
    genes <- present_genes(seurat_obj, retained_marker_genes)
    if (!length(genes))
        return(plot_empty("No marker genes available in object"))
    style_retained_marker_dotplot(SeuratExtend::DotPlot2(seurat_obj, features = genes, group.by = "cell_type",
        show_grid = FALSE, flip = TRUE))
}
