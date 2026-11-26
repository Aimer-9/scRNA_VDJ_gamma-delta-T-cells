subset_retained_vd1_vd2 <- function(seurat_obj) {
    cells <- rownames(seurat_obj@meta.data)[as.character(seurat_obj$cell_type) %in% retained_vd1_vd2_cell_types]
    if (!length(cells))
        stop("No configured Vd1/Vd2 cell types found in `cell_type` metadata.", call. = FALSE)
    subset(seurat_obj, cells = cells)
}
