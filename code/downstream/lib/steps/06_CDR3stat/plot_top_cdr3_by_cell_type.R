plot_top_cdr3_by_cell_type <- function(annotation) {
  summarise_cdr3_frequency(annotation, c("cell_type")) %>%
    ggplot(aes(x = rank, y = percent, color = cell_type)) +
    geom_line() +
    geom_point() +
    facet_grid(cell_type ~ chain) +
    theme_test() +
    theme(
      legend.position = "bottom",
      strip.background = element_blank()
    ) +
    scale_color_manual(values = color_celltype) +
    scale_x_continuous(
      breaks = seq(0, top_cdr3_plot_limit, by = 1),
      limits = c(1, top_cdr3_plot_limit)
    ) +
    labs(
      x = "Rank of CDR3 within each cell type and chain",
      y = "Percentage of cells with CDR3"
    )
}
