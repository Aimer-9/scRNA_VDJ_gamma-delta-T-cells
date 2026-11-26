get_umap_coordinate_limits <- function(seurat_obj, reduction = "umap.unintegrated") {
  coordinates <- Embeddings(seurat_obj, reduction)
  list(
    xlim = range(coordinates[, 1], finite = TRUE),
    ylim = range(coordinates[, 2], finite = TRUE)
  )
}
