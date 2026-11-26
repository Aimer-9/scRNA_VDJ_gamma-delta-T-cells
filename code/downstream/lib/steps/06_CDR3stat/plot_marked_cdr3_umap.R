plot_marked_cdr3_umap <- function(seurat_obj, marked_barcodes) {
  seurat_obj$mark <- ifelse(
    seurat_obj$barcode %in% marked_barcodes,
    expanded_cdr3_label,
    "other"
  )
  umap_plot <- DimPlot2(seurat_obj,
    features = "mark",
    reduction = "umap.unintegrated",
    theme = NoAxes(),
    label = FALSE,
    cols = setNames(c("red", "grey"), c(expanded_cdr3_label, "other"))
  )
  add_fixed_umap_coordinates(umap_plot)
}
