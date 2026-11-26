# Distinct sequence pairs require one productive delta and one productive gamma.
# Delta-bearing cell counts include single-chain and multi-chain cells as well.
summarise_marker_pairing_counts <- function(annotation, metadata, marker_cdr3) {
  required <- c("barcode", "chain", "cdr3")
  if (!all(required %in% names(annotation)) || !all(c("sample_name", "group") %in% names(metadata)))
    stop("Missing CDR3 pairing cell/receptor metadata")
  barcode <- if ("barcode" %in% names(metadata)) as.character(metadata$barcode) else rownames(metadata)
  if (is.null(barcode) || anyNA(barcode) || anyDuplicated(barcode) || any(!nzchar(barcode)))
    stop("CDR3 pairing requires unique final-cell barcodes")
  cells <- data.frame(barcode = barcode, sample_name = as.character(metadata$sample_name),
    group = as.character(metadata$group), stringsAsFactors = FALSE)
  if (anyNA(cells)) stop("Missing CDR3 pairing sample identity")
  matched <- match(annotation$barcode, cells$barcode)
  present <- which(!is.na(matched))
  if ("sample_name" %in% names(annotation) &&
      (anyNA(annotation$sample_name[present]) || any(as.character(annotation$sample_name[present]) != cells$sample_name[matched[present]])))
    stop("VDJ annotations and final-cell sample identities disagree")
  records <- annotation[!is.na(matched) & annotation$chain %in% c("TRD", "TRG") &
    !is.na(annotation$cdr3) & nzchar(as.character(annotation$cdr3)), required, drop = FALSE]
  if ("productive" %in% names(annotation)) {
    productive <- tolower(as.character(annotation$productive)) %in% c("true", "t", "1")
    selected <- !is.na(matched) & annotation$chain %in% c("TRD", "TRG") &
      !is.na(annotation$cdr3) & nzchar(as.character(annotation$cdr3)) & productive
    records <- annotation[selected, required, drop = FALSE]
  }
  records <- unique(data.frame(barcode = as.character(records$barcode), chain = as.character(records$chain),
    cdr3 = as.character(records$cdr3), stringsAsFactors = FALSE))
  delta <- records[records$chain == "TRD", c("barcode", "cdr3"), drop = FALSE]
  gamma <- records[records$chain == "TRG", c("barcode", "cdr3"), drop = FALSE]
  names(delta)[2] <- "CDR3d";names(gamma)[2] <- "CDR3g"
  nd <- table(delta$barcode);ng <- table(gamma$barcode)
  membership <- delta[delta$CDR3d %in% marker_cdr3, , drop = FALSE]
  membership$n_TRD <- as.integer(nd[membership$barcode])
  membership$n_TRG <- as.integer(ng[membership$barcode]);membership$n_TRG[is.na(membership$n_TRG)] <- 0L
  membership$single_pair <- membership$n_TRD == 1 & membership$n_TRG == 1
  membership$ambiguous_pair <- membership$n_TRD > 1 | membership$n_TRG > 1
  membership$no_gamma <- membership$n_TRD == 1 & membership$n_TRG == 0
  membership$sample_name <- cells$sample_name[match(membership$barcode, cells$barcode)]
  membership$group <- cells$group[match(membership$barcode, cells$barcode)]
  single <- membership$barcode[membership$single_pair]
  pair_cells <- merge(delta[delta$barcode %in% single, , drop = FALSE],
    gamma[gamma$barcode %in% single, , drop = FALSE], by = "barcode", sort = FALSE)
  pair_cells$sample_name <- cells$sample_name[match(pair_cells$barcode, cells$barcode)]
  pair_cells$group <- cells$group[match(pair_cells$barcode, cells$barcode)]
  if (nrow(membership)) {
    counts <- data.frame(CDR3d = membership$CDR3d, cells_with_CDR3d = 1L,
      single_pair_cells = as.integer(membership$single_pair), ambiguous_pair_cells = as.integer(membership$ambiguous_pair),
      no_gamma_cells = as.integer(membership$no_gamma))
    summary <- stats::aggregate(. ~ CDR3d, counts, sum)
  } else summary <- data.frame(CDR3d = character(), cells_with_CDR3d = integer(),
    single_pair_cells = integer(), ambiguous_pair_cells = integer(), no_gamma_cells = integer())
  if (!marker_cdr3 %in% summary$CDR3d) summary <- rbind(summary,
    data.frame(CDR3d = marker_cdr3, cells_with_CDR3d = 0L, single_pair_cells = 0L,
      ambiguous_pair_cells = 0L, no_gamma_cells = 0L))
  pair_counts <- table(unique(pair_cells[c("CDR3d", "CDR3g")])$CDR3d)
  summary$distinct_CDR3g_d_pairs <- as.integer(pair_counts[summary$CDR3d])
  summary$distinct_CDR3g_d_pairs[is.na(summary$distinct_CDR3g_d_pairs)] <- 0L
  summary$is_marker <- summary$CDR3d %in% marker_cdr3
  summary <- summary[order(-summary$cells_with_CDR3d, summary$CDR3d), , drop = FALSE]
  if (nrow(pair_cells)) {
    pairs <- stats::aggregate(barcode ~ CDR3d + CDR3g, pair_cells, function(x) length(unique(x)))
    names(pairs)[3] <- "cells_with_pair"
    pairs <- pairs[order(-pairs$cells_with_pair, pairs$CDR3g), , drop = FALSE]
    pairs$percent_of_marker_cells <- 100 * pairs$cells_with_pair / summary$cells_with_CDR3d[1]
    pairs$percent_of_single_pair_cells <- 100 * pairs$cells_with_pair / summary$single_pair_cells[1]
  } else pairs <- data.frame(CDR3d = character(), CDR3g = character(), cells_with_pair = integer(),
    percent_of_marker_cells = numeric(), percent_of_single_pair_cells = numeric())
  rownames(summary) <- NULL
  list(summary = summary, pairs = pairs, pair_cells = pair_cells, membership = membership)
}
