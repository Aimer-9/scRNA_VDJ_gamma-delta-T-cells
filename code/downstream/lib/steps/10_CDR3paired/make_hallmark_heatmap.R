make_hallmark_heatmap <- function(seurat_obj, pathways, group_by = "cell_type", companion_name = NULL) {
  # Generic 2D Hallmark heatmap: rows are pathways and columns are categories
  # from group_by, usually cell_type. The clone-specific heatmap below uses a
  # custom ComplexHeatmap because it needs a third dimension as column splits.
  seurat_obj <- GeneSetAnalysis(seurat_obj, genesets = hall50$human)
  scores <- seurat_obj@misc$AUCell$genesets
  if (!is.null(companion_name)) save_hallmark_pseudobulk(scores, seurat_obj,
    companion_name, population_cols = group_by, pathways = pathways,
    min_cells = hallmark_pseudobulk_min_cells, overwrite = force_ranked_plot)
  stats <- CalcStats(scores[pathways, , drop = FALSE], f = seurat_obj@meta.data[[group_by]])
  rownames(stats) <- format_hallmark_pathway_labels(rownames(stats))
  SeuratExtend::Heatmap(stats, lab_fill = "zscore") +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
      axis.text.x.bottom = element_text(angle = 90, hjust = 1, vjust = 0.5)
    )
}
