get_present_comparisons <- function(seurat_obj, comparisons) {
  present_cell_types <- unique(as.character(seurat_obj$cell_type))
  keep <- vapply(
    comparisons,
    function(pair) all(pair %in% present_cell_types),
    logical(1)
  )
  missing_comparisons <- names(comparisons)[!keep]
  if (length(missing_comparisons) > 0) {
    message("Skipping missing cell-type comparison(s): ", paste(missing_comparisons, collapse = ", "))
  }
  comparisons[keep]
}
