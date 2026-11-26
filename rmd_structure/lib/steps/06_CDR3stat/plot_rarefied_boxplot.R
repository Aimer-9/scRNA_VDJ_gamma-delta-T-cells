# Boxes summarize biological samples, using one common-depth median per sample.
plot_rarefied_boxplot <- function(result, suffix = "", font_size = 14,
    facet_spacing_mm = 1.5, group_order = group_levels) {
  metrics <- c("richness", "shannon", "gini")
  labels <- c(richness = "CDR3 richness", shannon = "Shannon diversity",
    gini = "Gini inequality")
  text_theme <- ggplot2::theme(
    text = ggplot2::element_text(size = font_size),
    axis.text = ggplot2::element_text(size = font_size),
    axis.title = ggplot2::element_text(size = font_size),
    axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, size = font_size),
    strip.text = ggplot2::element_text(size = font_size),
    strip.background = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(size = font_size + 2),
    plot.subtitle = ggplot2::element_text(size = font_size),
    plot.caption = ggplot2::element_text(size = font_size),
    panel.spacing = grid::unit(facet_spacing_mm, "mm"),
    legend.position = "none")
  data <- result$standardized
  if (!nrow(data)) {
    plot <- ggplot2::ggplot() + ggplot2::theme_void(base_size = font_size) +
      ggplot2::labs(title = paste0("No samples eligible for sampling boxplots", suffix))
  } else {
    data <- data[data$metric %in% metrics, , drop = FALSE]
    data$metric <- factor(data$metric, levels = metrics)
    data$chain <- factor(data$chain, levels = c("TRD", "TRG", "TRD_TRG_pair"))
    data$group <- factor(data$group, levels = group_order)
    if (anyNA(data$group)) stop("Unrecognized condition in sampling boxplot; review group_levels")
    plot <- ggplot2::ggplot(data, ggplot2::aes(group, median, fill = group)) +
      ggplot2::geom_boxplot(width = .6, outlier.shape = NA, alpha = .45) +
      ggplot2::geom_point(shape = 21, size = 2.8,
        position = ggplot2::position_jitter(width = .12, height = 0, seed = 1234L)) +
      ggplot2::facet_grid(metric ~ chain, scales = "free_y",
        labeller = ggplot2::labeller(metric = labels)) +
      ggplot2::theme_bw(base_size = font_size) +
      ggplot2::labs(x = NULL, y = NULL,
        title = paste0("Depth-standardized TCR diversity and clonality", suffix),
        subtitle = "One point per sample: median across repeated equal-cell subsampling",
        caption = "Boxes summarize sample medians within each condition; sampling iterations are not independent samples.")
    if (exists("color_group", inherits = TRUE)) plot <- plot +
      ggplot2::scale_fill_manual(values = get("color_group", inherits = TRUE))
  }
  plot <- plot + text_theme
  attr(plot, "publication_theme_override") <- text_theme
  plot
}
