# Only cell-removal stages; zero-removal sample rechecks are omitted from the figure.
qc_workflow_stages <- function(repo_dir, run_dir = NULL, stats_csv = NULL) {
  if (!is.null(run_dir) && !is.null(stats_csv)) stop("Choose run_dir or stats_csv, not both", call. = FALSE)
  paths <- file.path(repo_dir, "code/downstream", c("1_ReadData.R", "2_DataClean.R", "3_ClusterFiltering.R"))
  excluded <- read_qc_workflow_setting(paths[1], "excluded_sample_id")
  mt <- read_qc_workflow_setting(paths[2], "max_percent_mt")
  trd <- read_qc_workflow_setting(paths[2], "max_trd_chains")
  trg <- read_qc_workflow_setting(paths[2], "max_trg_chains")
  first <- read_qc_workflow_setting(paths[3], "first_remove_clusters")
  second <- read_qc_workflow_setting(paths[3], "second_remove_clusters")
  res1 <- read_qc_workflow_setting(paths[3], "first_filter_resolution")
  res2 <- read_qc_workflow_setting(paths[3], "second_filter_resolution")
  data <- data.frame(stage_order = 1:8,
    title = c("Sample exclusion", "Sample inclusion recheck", "Mitochondrial QC", "Receptor presence",
      "Receptor multiplicity", "Sample inclusion recheck", "Cluster filtering · round 1", "Cluster filtering · round 2"),
    rule = c(paste("Exclude", paste(excluded, collapse = ", ")), "Retain configured included samples",
      paste0("Keep finite percent.mt ≤ ", mt, "%"), "Keep TRD > 0 OR TRG > 0",
      paste0("Keep TRD ≤ ", trd, " AND TRG ≤ ", trg), "Retain configured included samples",
      paste0("Remove clusters ", paste(first, collapse = "/"), " · resolution ", res1),
      paste0("Remove cluster ", paste(second, collapse = "/"), " · resolution ", res2)),
    before_cells = NA_real_, after_cells = NA_real_, filtered_cells = NA_real_,
    stringsAsFactors = FALSE)
  if (!is.null(run_dir)) {
    candidates <- file.path(run_dir, "table", c("filtering_stage_summary.csv", "filtering_stats_by_sample.csv"))
    available <- candidates[file.exists(candidates)]
    if (!length(available)) stop("No combined filtering-count CSV under ", file.path(run_dir, "table"), call. = FALSE)
    stats_csv <- available[1]
  }
  if (!is.null(stats_csv)) {
    stats <- read_qc_workflow_counts(stats_csv)
    index <- match(data$stage_order, stats$stage_order)
    for (column in c("before_cells", "after_cells", "filtered_cells")) data[[column]] <- stats[[column]][index]
  }
  primary <- data$stage_order %in% c(1,3,4,5,7,8)
  data <- data[primary | (!is.na(data$filtered_cells) & data$filtered_cells > 0), , drop = FALSE]
  original <- data$before_cells[1]
  data$original_cells <- rep(original, nrow(data))
  data$percent_removed <- ifelse(data$before_cells > 0, 100 * data$filtered_cells / data$before_cells, NA_real_)
  data$cumulative_retention_percent <- if (is.finite(original) && original > 0)
    100 * data$after_cells / original else rep(NA_real_, nrow(data))
  data$counts_available <- is.finite(data$before_cells) & is.finite(data$after_cells)
  rownames(data) <- NULL
  data
}
