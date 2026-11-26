make_hallmark_heatmap <- function(scores, groups, pathways = NULL, column_angle = 90, square_cells = FALSE) {
    if (!is.null(pathways)) {
        pathways <- pathways[pathways %in% rownames(scores)]
        scores <- scores[pathways, , drop = FALSE]
    }
    stats <- CalcStats(scores, f = groups)
    rownames(stats) <- format_hallmark_pathway_labels(rownames(stats))
    heatmap <- SeuratExtend::Heatmap(stats, lab_fill = "zscore") + theme(axis.text.x = element_text(angle = column_angle,
        hjust = 1, vjust = 0.5), axis.text.x.bottom = element_text(angle = column_angle, hjust = 1, vjust = 0.5))
    if (square_cells)
        heatmap <- heatmap + coord_fixed()
    heatmap
}
