# Older copied downstream scripts still call these names. Keep them compatible
# while routing every collection to one figure instead of numbered parts.
save_plot_pages <- function(plots, filename, width, height, per_page = 2, overwrite = FALSE, orientation = "auto") {
  save_combined_plots(plots, filename, width, height, overwrite = overwrite, orientation = orientation)
}
