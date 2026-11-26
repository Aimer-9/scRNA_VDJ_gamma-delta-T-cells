# Compare full repertoires with median common-depth estimates without changing statistics.
plot_full_vs_rarefied <- function(result, suffix = "", font_size = 14,
    facet_spacing_mm = 1.5, group_order = group_levels,
    method_colors = c(`Full data` = "#0072B2", Sampling = "#D55E00")) {
  if (!is.finite(font_size) || font_size <= 12) stop("Rarefaction comparison font size must exceed 12 pt")
  metrics <- c("richness", "shannon", "gini", "max_clone_fraction")
  labels <- c(richness = "CDR3 richness", shannon = "Shannon diversity",
    gini = "Gini inequality", max_clone_fraction = "Largest clone\nfraction")
  text_theme <- ggplot2::theme(
    text = ggplot2::element_text(size = font_size),
    axis.text = ggplot2::element_text(size = font_size),
    axis.title = ggplot2::element_text(size = font_size),
    axis.text.x = ggplot2::element_text(size = font_size, angle = 60, hjust = 1),
    legend.text = ggplot2::element_text(size = font_size),
    legend.title = ggplot2::element_text(size = font_size),
    strip.text = ggplot2::element_text(size = font_size),
    strip.background = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(size = font_size + 2),
    plot.subtitle = ggplot2::element_text(size = font_size),
    plot.caption = ggplot2::element_text(size = font_size),
    panel.spacing = grid::unit(facet_spacing_mm, "mm"),
    strip.switch.pad.grid = grid::unit(0.5, "mm"),
    legend.position = "bottom", legend.box = "vertical",
    legend.margin = ggplot2::margin(0, 0, 0, 0),
    plot.margin = ggplot2::margin(5, 5, 5, 5))
  if (!nrow(result$standardized)) {
    plot <- ggplot2::ggplot() + ggplot2::theme_void(base_size = font_size) +
      ggplot2::labs(title = "No sample meets the rarefaction depth/minimum-cell criteria")
  } else {
    data <- result$standardized[result$standardized$metric %in% metrics, , drop = FALSE]
    data$metric <- factor(data$metric, levels = metrics)
    data$chain <- factor(data$chain, levels = c("TRD", "TRG", "TRD_TRG_pair"))
    data$group <- factor(data$group, levels = group_order)
    if (anyNA(data$group)) stop("Unrecognized condition in rarefaction comparison; review group_levels")
    full <- data
    full$median <- full$lower <- full$upper <- full$full_value
    full$method <- "Full data"
    data$method <- "Sampling"
    data <- rbind(full, data)
    data$method <- factor(data$method, levels = c("Full data", "Sampling"))
    groups <- group_order[group_order %in% as.character(data$group)]
    samples <- unique(data[c("group", "sample_name")])
    samples <- samples[order(samples$group, samples$sample_name), , drop = FALSE]
    # Keep sample/method pairs distinct even when full and sampled values coincide.
    samples$offset <- ave(seq_len(nrow(samples)), samples$group, FUN = function(x)
      (seq_along(x) - (length(x) + 1) / 2) * 0.9 / length(x))
    samples$pair_offset <- ave(seq_len(nrow(samples)), samples$group, FUN = function(x)
      rep(0.225 / length(x), length(x)))
    index <- match(data$sample_name, samples$sample_name)
    data$x <- match(as.character(data$group), groups) + samples$offset[index] +
      ifelse(data$method == "Full data", -1, 1) * samples$pair_offset[index]
    plot <- ggplot2::ggplot(data, ggplot2::aes(x, median, color = method)) +
      ggplot2::geom_line(ggplot2::aes(group = sample_name), color = "grey70", linewidth = 0.3) +
      ggplot2::geom_linerange(ggplot2::aes(ymin = lower, ymax = upper), linewidth = 0.4) +
      ggplot2::geom_point(ggplot2::aes(shape = method), size = 2.8) +
      ggplot2::scale_color_manual(values = method_colors, breaks = c("Full data", "Sampling"), drop = FALSE) +
      ggplot2::scale_shape_manual(values = c(`Full data` = 16, Sampling = 17), drop = FALSE) +
      ggplot2::scale_x_continuous(breaks = seq_along(groups), labels = groups,
        limits = c(0.5, length(groups) + 0.5), expand = ggplot2::expansion(mult = 0)) +
      ggplot2::facet_grid(metric ~ chain, scales = "free_y",
        labeller = ggplot2::labeller(metric = labels)) +
      ggplot2::theme_bw(base_size = font_size) +
      ggplot2::guides(color = ggplot2::guide_legend(order = 1, nrow = 1),
        shape = ggplot2::guide_legend(order = 1, nrow = 1)) +
      ggplot2::labs(x = NULL, y = NULL, color = "Repertoire", shape = "Repertoire",
        title = paste0("Full-data and depth-standardized TCR diversity", suffix),
        subtitle = "Each point is one sample; intervals show subsampling variation")
  }
  plot <- plot + text_theme
  # Keep plot-specific typography when the shared publication exporter adds its theme.
  attr(plot, "publication_theme_override") <- text_theme
  plot
}
