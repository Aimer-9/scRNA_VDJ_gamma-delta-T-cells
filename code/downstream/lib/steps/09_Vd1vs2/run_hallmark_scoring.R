run_hallmark_scoring <- function(seurat_obj) {
  GeneSetAnalysis(seurat_obj, genesets = hall50$human)
}
