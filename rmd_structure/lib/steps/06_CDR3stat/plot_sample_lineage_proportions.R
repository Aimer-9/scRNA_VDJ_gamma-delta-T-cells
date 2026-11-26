plot_sample_lineage_proportions <- function(data,
    colors = c(Vd1 = "#0072B2", Vd2 = "#D55E00", Both = "#CC79A7", Other = "#BDBDBD"),
    group_order = group_levels, sample_order = sample_name_levels) {
  samples <- unique(data[c("sample_name", "group")])
  samples <- samples[order(match(samples$group, group_order), match(samples$sample_name, sample_order),
    samples$sample_name), , drop = FALSE]
  data$sample_name <- factor(data$sample_name, levels = rev(samples$sample_name))
  data$lineage <- factor(data$lineage, levels = c("Vd1", "Vd2", "Both", "Other"))
  shown <- c("Vd1", "Vd2", intersect(c("Both", "Other"), as.character(data$lineage[data$cells > 0])))
  data <- data[data$lineage %in% shown, , drop = FALSE]
  data <- data[order(data$sample_name, data$lineage), , drop = FALSE]
  data$label <- ifelse(data$cells > 0 & data$lineage %in% c("Vd1", "Vd2"),
    sprintf("%.1f%%", data$percent_of_sample), "")
  # Match ggplot's reversed stack order; spread labels along the count axis.
  data$label_position <- ave(data$cells, data$sample_name,
    FUN = function(x) rev(cumsum(rev(x))) - x / 2)
  text_theme <- ggplot2::theme(
    text = ggplot2::element_text(size = 14), axis.text = ggplot2::element_text(size = 14),
    axis.text.x = ggplot2::element_text(angle = 0, hjust = .5, size = 14),
    axis.title = ggplot2::element_text(size = 14),
    legend.text = ggplot2::element_text(size = 14), legend.title = ggplot2::element_text(size = 14),
    plot.title = ggplot2::element_text(size = 16), plot.subtitle = ggplot2::element_text(size = 14),
    legend.position = "bottom")
  plot <- ggplot2::ggplot(data, ggplot2::aes(sample_name, cells, fill = lineage)) +
    ggplot2::geom_col(width = .8) +
    ggrepel::geom_label_repel(data = data[nzchar(data$label), , drop = FALSE],
      ggplot2::aes(y = label_position, label = label),
      direction = "y", seed = 1234L, max.overlaps = Inf,
      box.padding = .2, point.padding = 0, min.segment.length = 0,
      fill = "white", color = "black", label.size = 0, size = 4.3,
      show.legend = FALSE) +
    ggplot2::scale_fill_manual(values = colors,
      labels = c(Vd1 = "Vδ1 only", Vd2 = "Vδ2 only", Both = "Vδ1 + Vδ2", Other = "Neither / no productive TRD call")) +
    ggplot2::scale_y_continuous(labels = function(x) format(x, big.mark = ",", trim = TRUE),
      expand = ggplot2::expansion(mult = c(.03, .08))) +
    ggplot2::coord_flip() +
    ggplot2::theme_bw(base_size = 14) + text_theme +
    ggplot2::labs(x = NULL, y = "Number of final annotated cells", fill = "Productive VDJ calls",
      title = "Sample-specific Vδ1/Vδ2 proportions",
      subtitle = "Productive TRDV1/TRDV2 contigs define categories; denominator: all final cells per sample")
  attr(plot, "publication_theme_override") <- text_theme
  plot
}
