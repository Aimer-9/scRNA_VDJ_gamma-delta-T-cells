subset_from_cell_metadata <- function(seurat_obj, cell_metadata) {
  # Reconstruct the top-rank Seurat subset from cached cell IDs. If no cells
  # overlap, the cache belongs to a different upstream object and should be
  # regenerated with force_ranked_rds <- TRUE.
  selected_cells <- intersect(cell_metadata$cell_id, colnames(seurat_obj))
  if (length(selected_cells) == 0) {
    stop("No cells from top-rank cell metadata are present in the Seurat object.", call. = FALSE)
  }
  subset(seurat_obj, cells = selected_cells)
}
