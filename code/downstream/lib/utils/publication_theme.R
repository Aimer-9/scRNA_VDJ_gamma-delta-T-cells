publication_theme <- function() {
  size <- max(12, get0("publication_font_size", inherits = TRUE, ifnotfound = 12))
  title_size <- max(size, get0("publication_title_size", inherits = TRUE, ifnotfound = 14))
  family <- publication_font_family()
  # Partial theme preserves deliberate blank axes and plot-specific rotations.
  ggplot2::theme(
    text = ggplot2::element_text(size = size, family = family),
    plot.title = ggplot2::element_text(size = title_size, family = family),
    plot.subtitle = ggplot2::element_text(size = size, family = family),
    plot.caption = ggplot2::element_text(size = size, family = family),
    legend.title = ggplot2::element_text(size = size, family = family),
    legend.text = ggplot2::element_text(size = size, family = family),
    strip.text = ggplot2::element_text(size = size, family = family),
    strip.background = ggplot2::element_blank(),
    strip.background.x = ggplot2::element_blank(),
    strip.background.y = ggplot2::element_blank(),
    plot.tag = ggplot2::element_text(size = size, family = family))
}
