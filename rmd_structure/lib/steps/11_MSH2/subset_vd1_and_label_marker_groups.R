subset_vd1_and_label_marker_groups <- function(seurat_obj, marker_barcodes, annotation) {
  vd1_obj <- subset(seurat_obj, is_vd1_cell(cell_type))
  labels <- get_msh2_comparison_labels(vd1_obj@meta.data, marker_barcodes, annotation)
  vd1_obj$MSH2_marker_group <- factor(labels$MSH2_marker_group, levels = marker_levels)
  vd1_obj
}
