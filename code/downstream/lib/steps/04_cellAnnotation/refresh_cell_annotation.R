# Refresh labels when the configured cluster map changes, including cached redraws.
refresh_cell_annotation <- function(seurat_obj, checkpoint = NULL) {
  previous <- as.character(seurat_obj@meta.data$cell_type)
  seurat_obj <- annotate_cell_types(seurat_obj)
  if (!is.null(checkpoint) && !identical(previous, as.character(seurat_obj$cell_type))) {
    message("[ANNOTATE] Updating cell types from ", annotation_resolution, ": ", checkpoint)
    saveRDS(seurat_obj, checkpoint)
  }
  seurat_obj
}
