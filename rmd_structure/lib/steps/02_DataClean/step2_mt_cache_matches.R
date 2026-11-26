# A pre-existing RDS is reusable only after the completed step-2 audit records
# this QC policy and the subsequent receptor filters in the current stage order.
step2_mt_cache_matches <- function(path, max_percent_mt = 20) {
  if (!file.exists(path)) return(FALSE)
  stats <- tryCatch(read.csv(path, stringsAsFactors = FALSE), error = function(e) NULL)
  required <- c("filter_name", "stage_order", "threshold_percent_mt_lte")
  if (is.null(stats) || !all(required %in% names(stats))) return(FALSE)
  mt <- stats$filter_name %in% "percent_mt_cutoff"
  terminal <- stats$filter_name %in% "limit_TRD_TRG_chains"
  isTRUE(any(mt) && any(terminal) && all(!is.na(stats$threshold_percent_mt_lte[mt])) &&
    all(stats$threshold_percent_mt_lte[mt] == max_percent_mt) &&
    all(stats$stage_order[mt] == 3L) && all(stats$stage_order[terminal] == 5L))
}
