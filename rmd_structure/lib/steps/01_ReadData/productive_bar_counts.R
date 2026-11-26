# Contig denominator includes every annotation row from included samples, even
# outside GEX calls. Cell denominator includes every included GEX barcode once.
productive_bar_counts <- function(annotation, metadata, by = "sample_name") {
  stopifnot(by %in% names(annotation), by %in% names(metadata),
    all(c("barcode", "productive") %in% names(annotation)), "barcode" %in% names(metadata))
  if (anyNA(metadata$barcode) || anyDuplicated(metadata$barcode))
    stop("GEX cell barcodes must be unique and nonmissing")
  keys <- unique(as.character(metadata[[by]]))
  keys <- keys[!is.na(keys)]
  rows <- lapply(keys, function(key) {
    contigs <- annotation[!is.na(annotation[[by]]) & as.character(annotation[[by]]) == key, , drop = FALSE]
    cells <- metadata$barcode[!is.na(metadata[[by]]) & as.character(metadata[[by]]) == key]
    productive <- tolower(as.character(contigs$productive)) %in% c("true", "t", "1")
    totals <- c(nrow(contigs), length(cells))
    positive <- c(sum(productive), sum(cells %in% contigs$barcode[productive]))
    data.frame(category = key, metric = rep(c("Productive contigs / all contigs",
      "Productive cells / all GEX cells"), each = 2),
      productive = rep(c("Productive", "Other"), 2),
      count = as.vector(rbind(positive, totals - positive)),
      denominator = rep(totals, each = 2))
  })
  result <- do.call(rbind, rows)
  result$percent <- ifelse(result$denominator > 0, 100 * result$count / result$denominator, NA_real_)
  result$percent_label <- ifelse(is.na(result$percent), "NA", sprintf("%.1f%%", result$percent))
  ordering <- if (is.factor(metadata[[by]])) levels(metadata[[by]]) else keys
  result$category <- factor(result$category, levels = rev(ordering))
  result$productive <- factor(result$productive, levels = c("Productive", "Other"))
  result$metric <- factor(result$metric, levels = c("Productive contigs / all contigs",
    "Productive cells / all GEX cells"))
  result
}
