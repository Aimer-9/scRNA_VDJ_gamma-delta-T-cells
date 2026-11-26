add_msh2_marker_metadata <- function(seurat_obj, marker_barcodes, annotation) {
  labels <- get_msh2_comparison_labels(seurat_obj@meta.data, marker_barcodes, annotation)
  seurat_obj$MSH2_marker_cdr3 <- factor(labels$MSH2_marker_cdr3,
    levels = c("Control", "Non-Marker", "Marker"))
  seurat_obj
}
