write_publication_plot <- function(plot, paths, width, height, dpi = 300, include_pdf = TRUE) {
    theme <- publication_theme()
  override <- attr(plot, "publication_theme_override", exact = TRUE)
  if (!is.null(override)) theme <- theme + override
    if (inherits(plot, "patchwork")) {
        plot <- plot & theme
    }
    else if (is_ggplot_object(plot)) {
        plot <- plot + theme
    }
  plot <- enforce_publication_typography(plot)
    ggplot2::ggsave(paths[[1]], plot, width = width, height = height, dpi = dpi, units = "in")
    svg_path <- if (include_pdf)
        paths[[3]]
    else paths[[2]]
    if (include_pdf) {
        ggplot2::ggsave(paths[[2]], plot, width = width, height = height, units = "in", device = publication_pdf_device(),
            family = publication_pdf_family())
    }
    ggplot2::ggsave(svg_path, plot, width = width, height = height, units = "in", device = grDevices::svg,
        family = publication_font_family())
    invisible(NULL)
}
