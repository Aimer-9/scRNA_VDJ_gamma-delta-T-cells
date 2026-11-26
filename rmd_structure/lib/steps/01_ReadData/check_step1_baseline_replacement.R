check_step1_baseline_replacement <- function(current, baseline_path, cached_rds, rebuild = FALSE) {
  if (isTRUE(rebuild) || !any(file.exists(cached_rds))) return(invisible(TRUE))
  guidance <- "Rebuild step-1 RDS files with force_read_data = TRUE (or rebuild_data = TRUE in the Rmd), using the same Cell Ranger inputs."
  if (!file.exists(baseline_path)) {
    stop("Existing step-1 RDS files have no original-count table. ", guidance, call. = FALSE)
  }
  previous <- read.csv(baseline_path, stringsAsFactors = FALSE)
  columns <- c("sample_id", "pre_exclusion_gex_cells", "post_sample_exclusion_gex_cells")
  if (!all(columns %in% names(previous))) stop("Existing step-1 baseline table is incomplete. ", guidance, call. = FALSE)
  previous <- previous[order(previous$sample_id), columns, drop = FALSE]
  current <- current[order(current$sample_id), columns, drop = FALSE]
  rownames(previous) <- rownames(current) <- NULL
  if (!isTRUE(all.equal(previous, current, check.attributes = FALSE))) {
    stop("Refusing to replace the original-count table while keeping existing step-1 RDS files: sample counts or sample exclusions changed. ",
      guidance, call. = FALSE)
  }
  invisible(TRUE)
}
