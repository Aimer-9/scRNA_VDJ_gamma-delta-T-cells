save_marker_cdr3_sample_barplot <- function(annotation, metadata, marker_cdr3, marker_sample, reference_sample, samples) {
  prepared <- prepare_marker_cdr3_detection_panels(annotation, metadata, marker_cdr3, samples)
  # Preserve the complete delta detection table alongside the focused two-chain view.
  utils::write.csv(prepared$delta_all_samples, file.path(table_dir, "msh2_marker_cdr3_detection_by_sample.csv"), row.names = FALSE)
  utils::write.csv(prepared$data, file.path(table_dir, "msh2_marker_cdr3_detection_selected_samples.csv"), row.names = FALSE)
  utils::write.csv(prepared$dominant_gamma, file.path(table_dir, "msh2_marker_dominant_cdr3g_selection.csv"), row.names = FALSE)
  save_plot(plot_marker_cdr3_sample_barplot(prepared$data, marker_sample, reference_sample),
    "msh2_marker_cdr3_detection_by_sample_barplot", 16, 7,
    overwrite = force_msh2_plot, fit = FALSE)
  invisible(prepared)
}
