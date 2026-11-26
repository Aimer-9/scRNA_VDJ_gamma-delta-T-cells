write_filter_stats <- function(stats, path, save_plot = NULL) {
    write.csv(stats, path, row.names = FALSE)
    table_dir <- dirname(path)
    paths <- file.path(table_dir, c("1_ReadData_filter_stats_by_sample.csv", "2_DataClean_filter_stats_by_sample.csv",
        "3_ClusterFiltering_filter_stats_by_sample.csv"))
    tables <- lapply(paths[file.exists(paths)], read.csv, stringsAsFactors = FALSE)
    combined <- dplyr::arrange(dplyr::bind_rows(tables), stage_order, sample_id)
    write.csv(combined, file.path(table_dir, "filtering_stats_by_sample.csv"), row.names = FALSE)
  # Per-stage tables preserve every sample; pies show the origins of removals.
  if (!is.null(save_plot)) save_filter_stage_audits(stats, table_dir, save_plot)
  stage_summary <- combined |>
    dplyr::group_by(stage_order, filter_name, rule) |>
    dplyr::summarise(before_cells = sum(before_cells), after_cells = sum(after_cells),
      filtered_cells = sum(filtered_cells), .groups = "drop") |>
    dplyr::mutate(percent_removed_from_stage_input = ifelse(before_cells > 0,
      100 * filtered_cells / before_cells, NA_real_))
  write.csv(stage_summary, file.path(table_dir, "filtering_stage_summary.csv"), row.names = FALSE)
    invisible(stats)
}
