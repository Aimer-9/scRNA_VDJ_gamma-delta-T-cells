# Cell-level recovery uses all included GEX cells before receptor filtering.
# Cells without VDJ calls or productive contigs remain in the denominator;
# only productive TRD/TRG calls contribute to the respective numerators.
summarise_productive_recovery <- function(annotation, metadata) {
  stopifnot(all(c("barcode", "productive", "chain") %in% names(annotation)),
    all(c("barcode", "sample_name", "group") %in% names(metadata)))
  if (anyNA(metadata$barcode) || anyDuplicated(metadata$barcode)) stop("GEX cell barcodes must be unique and nonmissing")
  productive <- tolower(as.character(annotation$productive)) %in% c("true", "t", "1")
  calls <- annotation[productive, , drop = FALSE]
  trd <- unique(calls$barcode[calls$chain %in% "TRD"])
  trg <- unique(calls$barcode[calls$chain %in% "TRG"])
  samples <- unique(metadata[c("sample_name", "group")])
  rows <- lapply(seq_len(nrow(samples)), function(i) {
    cells <- metadata$barcode[metadata$sample_name == samples$sample_name[i] & metadata$group == samples$group[i]]
    selected <- intersect(cells, calls$barcode)
    counts <- c(TRD = sum(selected %in% trd), TRG = sum(selected %in% trg),
      either = sum(selected %in% union(trd, trg)), both = sum(selected %in% intersect(trd, trg)))
    all_contigs <- annotation$barcode %in% cells
    row <- data.frame(samples[i, , drop = FALSE], gex_cells = length(cells),
      productive_cells = length(selected), total_contigs_in_gex_cells = sum(all_contigs),
      productive_contigs_in_gex_cells = sum(all_contigs & productive),
      percent_productive_cells = if (length(cells)) 100 * length(selected) / length(cells) else NA_real_,
      percent_productive_contigs = if (any(all_contigs)) 100 * sum(all_contigs & productive) / sum(all_contigs) else NA_real_,
      recovery_denominator_cells = length(cells),
      recovery_denominator = "All included GEX cells before receptor filtering")
    for (type in names(counts)) {
      row[[paste0("cells_with_", type)]] <- unname(counts[type])
      row[[paste0("percent_", type)]] <- if (length(cells)) 100 * unname(counts[type]) / length(cells) else NA_real_
    }
    row
  })
  do.call(rbind, rows)
}
