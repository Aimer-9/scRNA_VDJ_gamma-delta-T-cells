get_umap_reduction <- function(seurat_obj) {
    if ("umap.unintegrated" %in% get_reduction_names(seurat_obj)) {
        return("umap.unintegrated")
    }
    if ("umap" %in% get_reduction_names(seurat_obj)) {
        return("umap")
    }
    stop("No UMAP reduction found. Expected `umap.unintegrated` or `umap`.", call. = FALSE)
}
