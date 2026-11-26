# Inclusive upper bound; missing/nonfinite measurements cannot pass RNA QC.
percent_mt_filter_plan <- function(metadata, max_percent_mt = 20) {
  if (length(max_percent_mt) != 1L || !is.numeric(max_percent_mt) ||
      !is.finite(max_percent_mt) || max_percent_mt < 0 || max_percent_mt > 100)
    stop("max_percent_mt must be a finite percentage between 0 and 100", call. = FALSE)
  if (!"percent.mt" %in% names(metadata) || !is.numeric(metadata$percent.mt))
    stop("RNA QC requires numeric percent.mt metadata from step 1", call. = FALSE)
  cells <- rownames(metadata)
  if (is.null(cells) || anyDuplicated(cells)) stop("RNA QC requires unique cell IDs")
  keep <- is.finite(metadata$percent.mt) & metadata$percent.mt <= max_percent_mt
  removed <- data.frame(cell_id = cells[!keep],
    sample_id = if ("orig.ident" %in% names(metadata)) as.character(metadata$orig.ident[!keep]) else rep(NA_character_, sum(!keep)),
    sample_name = if ("sample_name" %in% names(metadata)) as.character(metadata$sample_name[!keep]) else rep(NA_character_, sum(!keep)),
    percent.mt = metadata$percent.mt[!keep], max_percent_mt = rep(max_percent_mt, sum(!keep)),
    reason = ifelse(is.finite(metadata$percent.mt[!keep]),
      paste0("percent.mt > ", max_percent_mt), "Missing/nonfinite percent.mt"), stringsAsFactors = FALSE)
  list(cells = cells[keep], removed = removed)
}
