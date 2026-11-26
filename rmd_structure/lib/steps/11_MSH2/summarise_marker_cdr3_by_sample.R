# Sequence detection in all final annotated cells, using its own receptor-chain denominator.
summarise_marker_cdr3_by_sample <- function(annotation, metadata, marker_cdr3,
    sample_order = sample_name_levels, chain = "TRD") {
  if (length(chain) != 1 || !chain %in% c("TRD", "TRG")) stop("Detection chain must be TRD or TRG")
  if (!all(c("barcode", "chain", "cdr3") %in% names(annotation)) ||
      !all(c("sample_name", "group") %in% names(metadata))) stop("Missing marker detection sample/receptor metadata")
  barcode <- if ("barcode" %in% names(metadata)) as.character(metadata$barcode) else rownames(metadata)
  if (is.null(barcode) || anyNA(barcode) || any(!nzchar(barcode)) || anyDuplicated(barcode))
    stop("Marker detection requires unique final-cell barcodes")
  cells <- data.frame(barcode = barcode, sample_name = as.character(metadata$sample_name),
    group = as.character(metadata$group), stringsAsFactors = FALSE)
  if (anyNA(cells) || any(!nzchar(cells$sample_name)) || any(!nzchar(cells$group))) stop("Missing marker detection sample identity")
  samples <- unique(cells[c("sample_name", "group")])
  if (anyDuplicated(samples$sample_name)) stop("A marker detection sample belongs to multiple groups")
  samples <- samples[order(match(samples$sample_name, sample_order), samples$sample_name), , drop = FALSE]
  index <- match(annotation$barcode, cells$barcode)
  matched <- which(!is.na(index))
  if ("sample_name" %in% names(annotation) &&
      anyNA(annotation$sample_name[matched])) stop("Missing sample identity in matched VDJ annotation")
  if ("sample_name" %in% names(annotation) &&
      any(as.character(annotation$sample_name[matched]) != cells$sample_name[index[matched]]))
    stop("VDJ annotations and final-cell sample identities disagree")
  trd <- annotation[!is.na(index) & annotation$chain %in% chain, , drop = FALSE]
  if ("productive" %in% names(trd)) trd <- trd[tolower(as.character(trd$productive)) %in% c("true", "t", "1"), , drop = FALSE]
  trd <- trd[!is.na(trd$cdr3) & nzchar(as.character(trd$cdr3)), , drop = FALSE]
  # Repeated rows for one contig must not inflate exported contig counts.
  if ("contig_id" %in% names(trd) && !anyNA(trd$contig_id) && all(nzchar(as.character(trd$contig_id))))
    trd <- trd[!duplicated(trd[c("barcode", "contig_id")]), , drop = FALSE]
  rows <- lapply(seq_len(nrow(samples)), function(i) {
    sample <- samples[i, , drop = FALSE]
    barcodes <- cells$barcode[cells$sample_name == sample$sample_name]
    records <- trd[trd$barcode %in% barcodes, , drop = FALSE]
    marker <- records[records$cdr3 %in% marker_cdr3, , drop = FALSE]
    sample$total_annotated_cells <- length(barcodes)
    sample[[paste0("productive_", chain, "_cells")]] <- length(unique(records$barcode))
    sample$marker_cells <- length(unique(marker$barcode))
    sample[[paste0("productive_", chain, "_contigs")]] <- nrow(records)
    sample[[paste0("marker_", chain, "_contigs")]] <- nrow(marker)
    sample[[paste0("percent_marker_of_productive_", chain, "_cells")]] <- if (sample[[paste0("productive_", chain, "_cells")]] > 0)
      100 * sample$marker_cells / sample[[paste0("productive_", chain, "_cells")]] else NA_real_
    sample$detection_status <- if (!sample[[paste0("productive_", chain, "_cells")]]) paste("No productive", chain, "recovered") else
      if (sample$marker_cells > 0) "Detected" else "Not detected"
    sample$marker_cdr3 <- marker_cdr3
    sample
  })
  result <- do.call(rbind, rows);rownames(result) <- NULL
  result
}
