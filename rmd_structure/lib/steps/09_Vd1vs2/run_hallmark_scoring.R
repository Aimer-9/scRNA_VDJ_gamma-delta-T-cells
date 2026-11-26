run_hallmark_scoring <- function(seurat_obj) {
    cache <- file.path(rds_dir, "step09_hallmark_AUCell.rds")
    if (!rebuild_data && file.exists(cache)) {
      saved <- readRDS(cache)
      scores <- saved$genesets
      if (!is.null(scores) && setequal(colnames(scores), colnames(seurat_obj))) {
        saved$genesets <- scores[, colnames(seurat_obj), drop = FALSE]
        seurat_obj@misc$AUCell <- saved
        return(seurat_obj)
      }
    }
    seurat_obj <- GeneSetAnalysis(seurat_obj, genesets = hall50$human)
    saveRDS(seurat_obj@misc$AUCell, cache)
    seurat_obj
}
