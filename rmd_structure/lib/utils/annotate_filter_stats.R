annotate_filter_stats <- function(stats, original_sample_counts, stage_order = NA_integer_, rule = stats$threshold[1],
    numerical_thresholds = numeric(), removed_cluster_ids = character()) {
    baseline <- original_sample_counts
    if (!all(c("sample_id", "sample_name", "original_cells") %in% names(baseline)) || anyNA(baseline$sample_id) ||
        anyDuplicated(baseline$sample_id) || any(!is.finite(baseline$original_cells)) || any(baseline$original_cells <
        0) || any(baseline$original_cells != floor(baseline$original_cells))) {
        stop("Original sample counts must contain unique sample IDs and nonnegative integer cell counts")
    }
    if (anyDuplicated(stats$sample_id) || any(!stats$sample_id %in% baseline$sample_id)) {
        stop("Filter-stat samples must occur exactly once in the original sample-count reference")
    }
    index <- match(baseline$sample_id, stats$sample_id)
    filter_name <- unique(stats$filter_name)
    threshold <- unique(stats$threshold)
    if (length(filter_name) != 1L || length(threshold) != 1L)
        stop("Expected one filter rule per stage")
    result <- stats[index, , drop = FALSE]
    rownames(result) <- NULL
    result$filter_name <- filter_name
    result$threshold <- threshold
    result$sample_id <- baseline$sample_id
    result$sample_name <- normalise_sample_name_values(baseline$sample_name)
    for (column in c("before_cells", "after_cells", "filtered_cells")) result[[column]][is.na(index)] <- 0L
    if (anyNA(result[, c("before_cells", "after_cells", "filtered_cells")]) || any(result$before_cells <
        0 | result$after_cells < 0 | result$filtered_cells < 0) || any(result$filtered_cells != result$before_cells -
        result$after_cells)) {
        stop("Filtering counts must be nonnegative and reconcile before minus after with removed cells")
    }
  bad_counts <- result$before_cells > baseline$original_cells | result$after_cells > result$before_cells
  if (any(bad_counts)) {
    details <- sprintf(
      "%s (%s): original=%s, before=%s, after=%s",
      result$sample_id[bad_counts], result$sample_name[bad_counts],
      baseline$original_cells[bad_counts], result$before_cells[bad_counts], result$after_cells[bad_counts]
    )
    stop(paste(c(
      paste0("Stage counts exceed the original baseline or the stage input: stage ", stage_order, " / ", filter_name),
      details,
      "The step-1 original-count CSV and cached RDS inputs disagree.",
      "Check table/1_ReadData_pre_exclusion_samples.csv against rds/all_seurat_before_filtering.rds (step 2 input) or rds/all_seurat_2.rds (step 3 input).",
      "Rebuild the matching upstream checkpoints from the same Cell Ranger inputs; do not increase the original denominator to hide the mismatch."
    ), collapse = "\n"), call. = FALSE)
  }
    result$stage_order <- as.integer(stage_order)
    result$rule <- rule
    result$original_cells <- baseline$original_cells
    result$percent_removed_from_stage_input <- ifelse(result$before_cells > 0, round(100 * result$filtered_cells/result$before_cells,
        2), NA_real_)
    result$percent_filtered <- result$percent_removed_from_stage_input
    result$percent_remaining <- ifelse(result$before_cells > 0, round(100 * result$after_cells/result$before_cells,
        2), NA_real_)
    result$cumulative_retained_cells <- result$after_cells
    result$cumulative_retention_percent <- ifelse(result$original_cells > 0, round(100 * result$after_cells/result$original_cells,
        2), NA_real_)
    result$cumulative_removed_cells <- result$original_cells - result$after_cells
    result$cumulative_removed_percent <- ifelse(result$original_cells > 0, round(100 * result$cumulative_removed_cells/result$original_cells,
        2), NA_real_)
    result$cumulative_denominator <- "Cell Ranger filtered GEX cells before sample exclusion (step 1)"
    threshold_names <- c("percent_mt_lte", "trd_gt", "trg_gt", "trd_lte", "trg_lte", "cluster_resolution")
    if (length(numerical_thresholds) && (!is.numeric(numerical_thresholds) || is.null(names(numerical_thresholds)) ||
        any(!names(numerical_thresholds) %in% threshold_names))) {
        stop("Numerical thresholds must be a named numeric vector using supported threshold names")
    }
    for (name in threshold_names) {
        result[[paste0("threshold_", name)]] <- if (name %in% names(numerical_thresholds))
            numerical_thresholds[[name]]
        else NA_real_
    }
    result$removed_cluster_ids <- paste(removed_cluster_ids, collapse = ";")
    result
}
