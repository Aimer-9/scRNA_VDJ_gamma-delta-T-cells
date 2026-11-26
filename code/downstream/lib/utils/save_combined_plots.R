save_combined_plots <- function(plots, filename, width, height, overwrite = FALSE, orientation = "auto", fit = TRUE, collect_guides = FALSE) {
  if (!length(plots)) return(invisible(NULL))
  if (length(plots) == 1L) {
    return(save_plot(plots[[1]], filename, width, height, overwrite = overwrite, orientation = orientation, fit = fit))
  }
  # Keep a logical figure in one file. Scale the canvas with panel count so
  # text and panels are not squeezed onto a single A4 page.
  size <- if (fit) fit_publication_size(width, height, orientation) else c(width = width, height = height)
  combined_plot <- patchwork::wrap_plots(plots, ncol = 1)
  if (collect_guides) {
    combined_plot <- combined_plot + patchwork::plot_layout(guides = "collect") &
      ggplot2::theme(legend.position = "bottom")
  }
  paths <- publication_output_paths(filename)
  if (!overwrite && skip_existing_output(paths, "publication plot")) return(invisible(NULL))
  write_publication_plot(combined_plot, paths, size[["width"]], size[["height"]] * length(plots))
}
