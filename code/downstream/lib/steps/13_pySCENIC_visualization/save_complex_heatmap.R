# ComplexHeatmap objects are drawn directly to graphics devices rather than
# passed to ggsave. The same checkpoint behavior is used as for ggplot output.
save_complex_heatmap <- function(heatmap, stem, width, height, overwrite) {
  if (inherits(heatmap, c("ggplot", "ggplot2::ggplot", "patchwork"))) {
    if (inherits(heatmap, c("ggplot", "ggplot2::ggplot"))) {
      heatmap <- heatmap + ggplot2::coord_fixed()
    }
    return(save_ggplot(heatmap, stem, width, height, overwrite))
  }
  paths <- paste0(stem, c(".png", ".pdf", ".svg"))
  if (!overwrite && all(file.exists(paths) & file.info(paths)$size > 0)) {
    message("[SKIP] Existing heatmap: ", paste(paths, collapse = ", "))
    return(invisible(FALSE))
  }
  size <- fit_publication_size(width, height)
  set_publication_heatmap_options()
  for (index in seq_along(paths)) {
    if (index == 1) grDevices::png(paths[[index]], width = size[["width"]], height = size[["height"]], units = "in", res = 300)
    if (index == 2) publication_pdf_device()(paths[[index]], width = size[["width"]], height = size[["height"]], family = publication_pdf_family())
    if (index == 3) grDevices::svg(paths[[index]], width = size[["width"]], height = size[["height"]], family = publication_font_family())
    ComplexHeatmap::draw(heatmap)
    grDevices::dev.off()
  }
  invisible(TRUE)
}
