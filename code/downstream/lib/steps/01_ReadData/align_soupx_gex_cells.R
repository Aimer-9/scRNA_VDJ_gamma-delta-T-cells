# A cached matrix may contain cells from the multi-level matrix rather than
# this sample's filtered matrix. Keep only the current sample's called cells,
# in their input order. Never synthesize missing cells or enlarge the baseline.
align_soupx_gex_cells <- function(counts, expected_barcodes, sample_id) {
  if (is.null(colnames(counts)) || anyNA(colnames(counts)) || anyDuplicated(colnames(counts))) {
    stop("SoupX matrix has invalid cell barcodes for ", sample_id, call. = FALSE)
  }
  missing <- setdiff(expected_barcodes, colnames(counts))
  if (length(missing)) {
    stop("SoupX cache for ", sample_id, " is missing ", length(missing),
      " current filtered GEX cells. Set force_soupx = TRUE and rebuild step 1; the cache cannot be reused.", call. = FALSE)
  }
  extras <- length(setdiff(colnames(counts), expected_barcodes))
  if (extras) message("[ALIGN] ", sample_id, ": dropping ", extras,
    " SoupX cells outside the current filtered GEX barcode set.")
  counts[, match(expected_barcodes, colnames(counts)), drop = FALSE]
}
