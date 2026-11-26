plot_top_cdr3_by_sample <- function(annotation, title = NULL) {
  summarise_cdr3_frequency(annotation, c("sample_name", "group")) %>%
    ggplot(aes(x = rank, y = percent, color = group)) +
    geom_line() +
    geom_point() +
    facet_grid(sample_name ~ chain) +
    theme_test() +
    theme(
      legend.position = "bottom",
      strip.background = element_rect(fill = "white")
    ) +
    scale_color_manual(values = color_group) +
    scale_x_continuous(
      breaks = seq(0, top_cdr3_plot_limit, by = 1),
      limits = c(1, top_cdr3_plot_limit)
    ) +
    labs(
      title = title,
      x = "Rank of CDR3 within each sample and chain",
      y = "Percentage of cells with CDR3"
    )
}
