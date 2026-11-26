plot_marked_cdr3_distribution <- function(seurat_obj, marked_barcodes) {
  mark <- ifelse(
    seurat_obj$barcode %in% marked_barcodes,
    expanded_cdr3_label,
    "other"
  )
  ClusterDistrBar(
    origin = mark,
    cluster = seurat_obj$cell_type,
    cols = color_celltype,
    width = 0.3
  )
}
