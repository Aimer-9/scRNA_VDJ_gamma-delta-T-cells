# Save both raster and vector forms. Existing non-empty pairs are checkpoints
# unless --overwrite is supplied.
save_ggplot <- function(plot, stem, width, height, overwrite) {
  paths <- paste0(stem, c(".png", ".pdf", ".svg"))
  if (!overwrite && all(file.exists(paths) & file.info(paths)$size > 0)) {
    message("[SKIP] Existing plot: ", paste(paths, collapse = ", "))
    return(invisible(FALSE))
  }
  size <- fit_publication_size(width, height)
  write_publication_plot(plot, paths, size[["width"]], size[["height"]])
  invisible(TRUE)
}
