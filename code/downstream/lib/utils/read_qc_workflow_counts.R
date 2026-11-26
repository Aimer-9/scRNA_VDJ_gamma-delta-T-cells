# Accept a stage summary or sample-by-stage audit without loading expression data.
read_qc_workflow_counts <- function(paths) {
  frames <- lapply(paths, function(path) {
    if (!file.exists(path)) stop("Missing filtering-count CSV: ", path, call. = FALSE)
    read.csv(path, stringsAsFactors = FALSE)
  })
  stats <- do.call(rbind, frames)
  required <- c("stage_order", "before_cells", "after_cells", "filtered_cells")
  if (!all(required %in% names(stats))) stop("Filtering CSV needs: ", paste(required, collapse = ", "), call. = FALSE)
  if (anyNA(stats$stage_order) || any(!stats$stage_order %in% 1:8) ||
      any(!is.finite(as.matrix(stats[required[-1]]))) ||
      any(as.matrix(stats[required[-1]]) < 0) ||
      any(as.matrix(stats[required[-1]]) != floor(as.matrix(stats[required[-1]]))) ||
      any(stats$after_cells > stats$before_cells) ||
      any(stats$filtered_cells != stats$before_cells - stats$after_cells))
    stop("Filtering counts must be nonnegative integers and reconcile before - removed = retained", call. = FALSE)
  if ("sample_id" %in% names(stats)) {
    if (anyNA(stats$sample_id) || anyDuplicated(stats[c("stage_order", "sample_id")]))
      stop("Duplicate or missing sample identities within a filtering stage", call. = FALSE)
    stats <- aggregate(stats[required[-1]], list(stage_order = stats$stage_order), sum)
  } else if (anyDuplicated(stats$stage_order)) {
    stop("Stage-summary rows must be unique", call. = FALSE)
  }
  needed <- c(1L, 3L, 4L, 5L, 7L, 8L)
  missing <- setdiff(needed, stats$stage_order)
  if (length(missing)) stop("Complete workflow requires filtering stages: ", paste(missing, collapse = ", "), call. = FALSE)
  stats <- stats[order(stats$stage_order), required]
  if (nrow(stats) > 1 && any(stats$before_cells[-1] != head(stats$after_cells, -1)))
    stop("Filtering counts are not continuous between stages; use one matching run", call. = FALSE)
  stats
}
