subset_from_cell_metadata <- function(seurat_obj, cell_metadata) {
    selected_cells <- intersect(cell_metadata$cell_id, colnames(seurat_obj))
    if (length(selected_cells) == 0) {
        stop("No cells from top-rank cell metadata are present in the Seurat object.", call. = FALSE)
    }
    subset(seurat_obj, cells = selected_cells)
}
