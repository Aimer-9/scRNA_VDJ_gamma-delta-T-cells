prepare_monocle_object <- function(seurat_obj) {
    if ("umap.unintegrated" %in% names(seurat_obj@reductions)) {
        seurat_obj@reductions$umap <- seurat_obj@reductions$umap.unintegrated
    }
    seurat_obj$sample <- seurat_obj$sample_name
    as.cell_data_set(seurat_obj)
}
