plot_clone_size_stacked_bar <- function(clone_classes) {
  if (nrow(clone_classes) == 0) {
    return(ggplot() +
      theme_void() +
      labs(title = "TCR clone-size classes: no data"))
  }

  plot_data <- clone_classes %>%
    group_by(group, chain, clone_size_class) %>%
    summarise(clone_cells = sum(clone_cells), .groups = "drop_last") %>%
    mutate(percent = clone_cells / sum(clone_cells) * 100) %>%
    ungroup()

  clone_size_colors <- c(
    "Rare (<0.1%)" = "#A6CEE3",
    "Large (0.1-1%)" = "#FDBF6F",
    "Hyperexpanded (>1%)" = "#E31A1C"
  )

  ggplot(plot_data, aes(x = group, y = percent, fill = clone_size_class)) +
    geom_col(width = 0.72, color = "white", linewidth = 0.25) +
    facet_wrap(~chain, nrow = 1) +
    scale_fill_manual(values = clone_size_colors, drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.03))) +
    theme_bw() +
    theme(
      legend.position = "bottom",
      strip.background = element_rect(fill = "white"),
      panel.grid.minor = element_blank()
    ) +
    labs(
      title = "TCR clone-size distribution across condition groups",
      x = NULL,
      y = "Cells in clone-size class (%)",
      fill = "Clone-size class"
    )
}
