# Enforce typography at export without reviving hidden labels or resizing points.
enforce_publication_typography <- function(plot) {
  minimum <- max(12, get0("publication_font_size", inherits = TRUE, ifnotfound = 12))
  family <- publication_font_family()
  clamp_theme <- function(value, parent = ggplot2::theme_get()) {
    effective <- parent + value
    result <- ggplot2::theme()
    for (name in unique(c(names(parent), names(value)))) {
      element <- tryCatch(ggplot2::calc_element(name, effective), error = function(e) NULL)
      if (inherits(element, "element_text")) {
        size <- if (is.null(element$size)) minimum else max(minimum, as.numeric(element$size))
        result[[name]] <- ggplot2::element_text(size = size, family = family)
      }
    }
    result
  }
  if (inherits(plot, "patchwork")) {
    plot$patches$plots <- lapply(plot$patches$plots, enforce_publication_typography)
    annotation_theme <- plot$patches$annotation$theme
    if (!is.null(annotation_theme)) plot$patches$annotation$theme <- annotation_theme + clamp_theme(annotation_theme)
  }
  if (is_ggplot_object(plot)) {
    plot <- plot + clamp_theme(plot$theme)
    plot$layers <- lapply(plot$layers, function(layer) {
      params <- layer$aes_params
      geom_params <- layer$geom_params
      defaults <- layer$geom$default_aes
      # Text/label/repel layers use mm by default; ordinary point sizes are untouched.
      if ("family" %in% names(defaults)) {
        params$family <- family
        units <- geom_params$size.unit
        min_size <- if (!is.null(units) && units == "pt") minimum else minimum / ggplot2::.pt
        # Comparison geoms use `size` for bracket strokes, not their labels.
        text_aes <- if (inherits(layer$geom, "GeomSignif")) "textsize" else
          if (inherits(layer$geom, "GeomBracket")) "label.size" else "size"
        size <- params[[text_aes]]
        if (is.null(size)) size <- defaults[[text_aes]]
        if (is.null(size)) size <- min_size
        params[[text_aes]] <- pmax(min_size, size)
      }
      if ("textsize" %in% names(geom_params))
        geom_params$textsize <- max(minimum / ggplot2::.pt, geom_params$textsize)
      ggplot2::ggproto(NULL, layer, aes_params = params, geom_params = geom_params)
    })
  }
  plot
}
