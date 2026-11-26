# Match by cell names, never by column position. The original Seurat UMAP and
# metadata are retained only for cells present in the AUCell result.
align_auc_and_seurat <- function(auc_matrix, seurat_obj, group_by, reduction) {
  if (!group_by %in% colnames(seurat_obj@meta.data)) {
    stop("Seurat metadata column not found: ", group_by, call. = FALSE)
  }
  if (!reduction %in% names(seurat_obj@reductions)) {
    stop(
      "Seurat reduction not found: ", reduction,
      ". Available: ", paste(names(seurat_obj@reductions), collapse = ", "),
      call. = FALSE
    )
  }

  common_cells <- intersect(colnames(auc_matrix), colnames(seurat_obj))
  if (length(common_cells) == 0L) {
    stop("No common cell IDs between AUCell loom and Seurat object.", call. = FALSE)
  }

  auc_matrix <- auc_matrix[, common_cells, drop = FALSE]
  seurat_obj <- subset(seurat_obj, cells = common_cells)
  seurat_obj <- seurat_obj[, common_cells]

  groups <- as.character(seurat_obj@meta.data[[group_by]])
  names(groups) <- colnames(seurat_obj)
  keep <- !is.na(groups) & groups != ""
  if (!any(keep)) {
    stop("No cells have a non-empty value in metadata column: ", group_by, call. = FALSE)
  }

  cells <- names(groups)[keep]
  list(
    auc = auc_matrix[, cells, drop = FALSE],
    seurat = seurat_obj[, cells],
    groups = groups[cells]
  )
}
