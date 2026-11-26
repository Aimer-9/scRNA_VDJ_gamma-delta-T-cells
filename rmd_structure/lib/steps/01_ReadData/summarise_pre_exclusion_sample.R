# Summarize original Cell Ranger calls without creating a Seurat object.
summarise_pre_exclusion_sample <- function(annotation, gex_barcodes, sample_id,
                                          sample_name, group, excluded, exclusion_reason) {
  required <- c("barcode", "chain", "productive")
  if (!all(required %in% names(annotation))) stop("Missing contig summary columns for ", sample_id)
  productive <- tolower(as.character(annotation$productive))
  productive <- ifelse(productive %in% c("true", "t", "1"), "true",
    ifelse(productive %in% c("false", "f", "0"), "false", "unknown"))
  productive[is.na(productive)] <- "unknown"
  chain <- as.character(annotation$chain)
  chain[is.na(chain) | chain == ""] <- "unknown"
  cell_call <- if ("is_cell" %in% names(annotation)) tolower(as.character(annotation$is_cell)) else rep("unknown", nrow(annotation))
  cell_call[is.na(cell_call) | cell_call == ""] <- "unknown"
  if (anyNA(gex_barcodes) || any(!nzchar(gex_barcodes))) stop("Invalid filtered GEX barcode for ", sample_id)
  gex_barcodes <- if (length(gex_barcodes)) unique(paste0(sample_id, "_", gex_barcodes)) else character()
  in_gex <- annotation$barcode %in% gex_barcodes
  productive_cells <- unique(annotation$barcode[in_gex & productive == "true"])
  trd <- unique(annotation$barcode[in_gex & productive == "true" & chain == "TRD"])
  trg <- unique(annotation$barcode[in_gex & productive == "true" & chain == "TRG"])
  n_cells <- length(gex_barcodes)
  summary <- data.frame(
    sample_id = sample_id, sample_name = sample_name, group = group,
    excluded = excluded, exclusion_reason = exclusion_reason,
    pre_exclusion_gex_cells = n_cells,
    below_1000_gex_cells = n_cells < 1000L,
    post_sample_exclusion_gex_cells = if (excluded) 0L else n_cells,
    cells_removed_by_sample_exclusion = if (excluded) n_cells else 0L,
    percent_removed_by_sample_exclusion = if (n_cells > 0L) if (excluded) 100 else 0 else NA_real_,
    total_contigs = nrow(annotation),
    productive_contigs = sum(productive == "true"),
    nonproductive_contigs = sum(productive == "false"),
    unknown_productivity_contigs = sum(productive == "unknown"),
    vdj_barcodes_all = length(unique(annotation$barcode)),
    gex_cells_with_any_contig = length(unique(annotation$barcode[in_gex])),
    gex_cells_with_any_productive_contig = length(productive_cells),
    gex_cells_with_productive_TRD = length(trd),
    gex_cells_with_productive_TRG = length(trg),
    gex_cells_with_productive_either = length(union(trd, trg)),
    gex_cells_with_productive_both = length(intersect(trd, trg)),
    recovery_denominator = "pre_exclusion_gex_cells",
    stringsAsFactors = FALSE
  )
  for (name in c("TRD", "TRG", "either", "both")) {
    summary[[paste0("percent_gex_cells_with_productive_", name)]] <- if (n_cells > 0L) {
      100 * summary[[paste0("gex_cells_with_productive_", name)]] / n_cells
    } else NA_real_
    summary[[paste0("percent_productive_cells_with_", name)]] <- if (length(productive_cells)) {
      100 * summary[[paste0("gex_cells_with_productive_", name)]] / length(productive_cells)
    } else NA_real_
  }
  summary$productive_cell_recovery_denominator <- "gex_cells_with_any_productive_contig"
  summary$percent_productive_contigs <- if (nrow(annotation)) 100 * sum(productive == "true") / nrow(annotation) else NA_real_
  summary$percent_gex_cells_with_any_productive_contig <- if (n_cells) 100 * length(productive_cells) / n_cells else NA_real_
  categories <- unique(data.frame(chain = chain, productive = productive, is_cell = cell_call))
  counts <- lapply(seq_len(nrow(categories)), function(i) {
    selected <- chain == categories$chain[i] & productive == categories$productive[i] & cell_call == categories$is_cell[i]
    data.frame(
      sample_id = sample_id, sample_name = sample_name, group = group,
      excluded = excluded, exclusion_reason = exclusion_reason,
      categories[i, , drop = FALSE],
      contigs = sum(selected), barcodes = length(unique(annotation$barcode[selected])),
      contigs_in_gex_cells = sum(selected & in_gex),
      gex_cells = length(unique(annotation$barcode[selected & in_gex])),
      stringsAsFactors = FALSE
    )
  })
  contigs <- if (length(counts)) do.call(rbind, counts) else data.frame(
    sample_id = character(), sample_name = character(), group = character(),
    excluded = logical(), exclusion_reason = character(), chain = character(),
    productive = character(), is_cell = character(), contigs = integer(),
    barcodes = integer(), contigs_in_gex_cells = integer(), gex_cells = integer()
  )
  list(samples = summary, contigs = contigs)
}
