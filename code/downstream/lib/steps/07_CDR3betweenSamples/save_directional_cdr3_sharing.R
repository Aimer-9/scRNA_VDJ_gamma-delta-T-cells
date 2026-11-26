save_directional_cdr3_sharing <- function(annotation, overwrite = FALSE) {
  data <- summarise_directional_cdr3_sharing(annotation, "sample_name", sample_name_levels)
  write.csv(data, file.path(table_dir, "shared_cdr3_between_samples_percent.csv"), row.names = FALSE)
  plot <- plot_directional_cdr3_sharing(data)
  n <- length(unique(data$sample_a))
  # Two receptor panels with square cells and room for both 12-pt percentage labels.
  save_plot(plot, "shared_cdr3_between_samples_percent", max(14, n * 1.6 + 6),
    max(8, n * .8 + 5), overwrite = overwrite, fit = FALSE)
  invisible(data)
}
