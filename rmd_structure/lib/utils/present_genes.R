present_genes <- function(seurat_obj, genes) {
    genes[genes %in% rownames(seurat_obj)]
}
