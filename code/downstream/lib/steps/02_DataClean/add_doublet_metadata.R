# Match by cell barcode/row name, not row position, before attaching scores.
add_doublet_metadata <- function(seurat_obj, doublet_metadata) {
  doublet_columns <- c(
    "scDblFinder.class", "scDblFinder.score",
    "scDblFinder.weighted", "scDblFinder.cxds_score"
  )
  missing_columns <- setdiff(doublet_columns, colnames(doublet_metadata))
  if (length(missing_columns)) {
    stop("Missing scDblFinder metadata: ", paste(missing_columns, collapse = ", "), call. = FALSE)
  }
  cell_ids <- rownames(seurat_obj@meta.data)
  if (!all(cell_ids %in% rownames(doublet_metadata))) {
    stop("scDblFinder metadata is missing cells from the filtered Seurat object.", call. = FALSE)
  }
  seurat_obj@meta.data[, doublet_columns] <- doublet_metadata[cell_ids, doublet_columns, drop = FALSE]
  seurat_obj
}
