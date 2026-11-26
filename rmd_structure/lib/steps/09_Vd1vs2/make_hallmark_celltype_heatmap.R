make_hallmark_celltype_heatmap <- function(celltype_stats, pathways = NULL) {
    if (!is.null(pathways)) {
        missing_pathways <- setdiff(pathways, rownames(celltype_stats))
        if (length(missing_pathways) > 0) {
            message("Skipping selected Hallmark pathway(s) absent from scores: ", paste(missing_pathways,
                collapse = ", "))
        }
        pathways <- intersect(pathways, rownames(celltype_stats))
        if (!length(pathways)) {
            stop("None of the selected Hallmark pathways are available in the score matrix.", call. = FALSE)
        }
        celltype_stats <- celltype_stats[pathways, , drop = FALSE]
    }
    rownames(celltype_stats) <- stringr::str_wrap(gsub("_", " ", format_hallmark_pathway_labels(rownames(celltype_stats))), width = 30)
    colnames(celltype_stats) <- stringr::str_wrap(colnames(celltype_stats), width = 16)
    style_hallmark_celltype_heatmap(SeuratExtend::Heatmap(celltype_stats, lab_fill = "zscore"))
}
