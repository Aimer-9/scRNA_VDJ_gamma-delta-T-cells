plot_unexpanded_lineage_diversity <- function(result, font_size = 14) {
  data <- result$standardized
  text_theme <- ggplot2::theme(text = ggplot2::element_text(size = font_size),
    axis.text = ggplot2::element_text(size = font_size), axis.title = ggplot2::element_text(size = font_size),
    strip.text = ggplot2::element_text(size = font_size), strip.background = ggplot2::element_blank(),
    legend.text = ggplot2::element_text(size = font_size), legend.title = ggplot2::element_text(size = font_size),
    panel.spacing = grid::unit(1.5, "mm"), legend.position = "bottom")
  if (!nrow(data)) {
    plot <- ggplot2::ggplot() + ggplot2::theme_void(base_size = font_size) +
      ggplot2::labs(title = "No matched Unexpanded Vδ1/Vδ2 samples meet the cell minimum")
  } else {
    metrics <- c("richness", "shannon", "gini")
    data <- data[data$metric %in% metrics, , drop = FALSE]
    data$metric <- factor(data$metric, levels = metrics)
    data$chain <- factor(data$chain, levels = c("TRD", "TRG", "TRD_TRG_pair"))
    samples <- c(intersect(sample_name_levels, unique(data$sample_name)), setdiff(unique(data$sample_name), sample_name_levels))
    data$sample_name <- factor(data$sample_name, levels = samples)
    offsets <- if (length(samples) == 1L) 0 else seq(-.12, .12, length.out = length(samples))
    data$x <- match(data$lineage, c("Vd1", "Vd2")) + offsets[match(data$sample_name, samples)]
    labels <- c(TRD = "CDR3δ", TRG = "CDR3γ", TRD_TRG_pair = "Paired CDR3δ–CDR3γ")
    for (chain in names(labels)) {
      depth <- result$depths$sampled_cells[result$depths$chain == chain]
      labels[chain] <- paste0(labels[chain], "\n", if (length(depth) && is.finite(depth)) paste0("n = ", depth, " cells/lineage") else "No eligible sample pairs")
    }
    plot <- ggplot2::ggplot(data, ggplot2::aes(x, median, color = sample_name, group = sample_name)) +
      ggplot2::geom_line(linewidth = .5) +
      ggplot2::geom_linerange(ggplot2::aes(ymin = lower, ymax = upper), linewidth = .4) +
      ggplot2::geom_point(size = 3) +
      ggplot2::scale_x_continuous(breaks = c(1,2), labels = c("Vδ1", "Vδ2"), limits = c(.6,2.4)) +
      ggplot2::facet_grid(metric ~ chain, scales = "free_y", drop = FALSE,
        labeller = ggplot2::labeller(chain = labels,
          metric = c(richness = "CDR3 richness", shannon = "Shannon diversity", gini = "Gini inequality"))) +
      ggplot2::theme_bw(base_size = font_size) +
      ggplot2::labs(x = NULL, y = NULL, color = "Unexpanded sample",
        title = "Unexpanded Vδ1 versus Vδ2 CDR3 diversity",
        subtitle = "Productive TRDV1-only/TRDV2-only contigs; dual calls excluded; equal depths across matched samples",
        caption = "Lines connect the same sample. Intervals show central 95% of subsampling draws, not biological confidence intervals.")
    if (exists("color_sample_name", inherits = TRUE)) plot <- plot + ggplot2::scale_color_manual(values = color_sample_name)
  }
  plot <- plot + text_theme
  attr(plot, "publication_theme_override") <- text_theme
  plot
}
