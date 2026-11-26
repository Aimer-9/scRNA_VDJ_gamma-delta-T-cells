save_marker_pairing_counts <- function(annotation, metadata, marker_cdr3) {
  result <- summarise_marker_pairing_counts(annotation, metadata, marker_cdr3)
  for (name in names(result)) utils::write.csv(result[[name]],
    file.path(table_dir, paste0("msh2_marker_pairing_counts_", name, ".csv")), row.names = FALSE)
  save_plot(plot_marker_pairing_counts(result, marker_cdr3), "msh2_marker_pairing_counts_barplot",
    16, max(8, nrow(result$pairs) * .35 + 3), overwrite = force_msh2_plot, fit = FALSE)
  invisible(result)
}
