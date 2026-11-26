get_hallmark_scores <- function(seurat_obj) {
    scores <- seurat_obj@misc$AUCell$genesets
    if (is.null(scores)) {
        stop("Missing AUCell hallmark scores after GeneSetAnalysis.", call. = FALSE)
    }
    scores
}
