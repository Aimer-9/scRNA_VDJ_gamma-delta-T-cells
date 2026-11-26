# Diagnostic only: rho is the estimated ambient-RNA contamination fraction;
# nUMIs is the cell's input UMI count. This plot imposes no cell cutoff.
make_soupx_plots <- function(contamination, sample_id, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  contamination$barcode <- rownames(contamination)

  p <- ggplot(contamination, aes(x = nUMIs, y = rho)) +
    geom_point(size = 0.35, alpha = 0.35) +
    scale_x_log10() +
    labs(
      title = paste(sample_id, "SoupX contamination estimate"),
      x = "UMIs per cell",
      y = "Estimated contamination fraction"
    ) +
    theme_classic()

  output_paths <- file.path(out_dir, paste0(sample_id, "_soupx_contamination", c(".png", ".pdf", ".svg")))
  if (output_files_exist(output_paths) && !force_read_data_plot) {
    message("[SKIP] Existing SoupX plot: ", paste(output_paths, collapse = ", "))
    return(invisible(NULL))
  } else if (output_files_exist(output_paths) && force_read_data_plot) {
    message("[FORCE] Rebuilding SoupX plot: ", paste(output_paths, collapse = ", "))
  }
  plot_size <- fit_publication_size(6, 4)
  write_publication_plot(p, output_paths, plot_size[["width"]], plot_size[["height"]])
}
