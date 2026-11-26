# Read the Gene Expression modality when Read10X returns multiple modalities.
read_10x_counts <- function(matrix_dir) {
  counts <- Read10X(matrix_dir)
  if (is.list(counts)) {
    if ("Gene Expression" %in% names(counts)) {
      counts <- counts[["Gene Expression"]]
    } else {
      counts <- counts[[1]]
    }
  }
  counts
}
