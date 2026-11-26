make_productive_count_plot <- function(counts) {
  dodge <- ggplot2::position_dodge(width = 0.8)
  ggplot2::ggplot(counts, ggplot2::aes(x = count, y = category, fill = productive)) +
    ggplot2::geom_col(position = dodge, width = 0.7, orientation = "y") +
    ggplot2::geom_text(ggplot2::aes(label = percent_label), position = dodge,
      hjust = -0.1, size = 4.23) +
    ggplot2::facet_grid(cols = ggplot2::vars(metric), scales = "free_x") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.22))) +
    ggplot2::scale_fill_manual(values = c(Productive = "#1fddff", Other = "#ff4b1f")) +
    ggplot2::theme_test(base_size = 12) +
    ggplot2::labs(x = "Count", y = NULL, fill = NULL,
      caption = "Labels: % of all contigs or all GEX cells. Other cells have no productive contig; other contigs include nonproductive/unknown calls.") +
    ggplot2::theme(legend.position = "bottom", strip.text = ggplot2::element_text(size = 12))
}
