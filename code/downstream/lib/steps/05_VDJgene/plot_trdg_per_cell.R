plot_trdg_per_cell <- function(trdg_summary) {
  ggplot(trdg_summary, aes(x = n_trd, y = n_trg)) +
    geom_point(
      aes(color = group, size = per),
      alpha = 0.7,
      position = position_dodge(width = 0.5)
    ) +
    vdj_bubble_size_scale() +
    scale_color_manual(values = color_group) +
    scale_x_continuous(breaks = 0:3) +
    scale_y_continuous(breaks = 0:3) +
    xlim(-0.5, 2.5) +
    ylim(-0.5, 2.5) +
    theme_bw() +
    vdj_bubble_legend() +
    labs(
      title = "TRD and TRG number per cell",
      x = "Number of TRD",
      y = "Number of TRG",
      size = "Percentage (%)",
      color = ""
    )
}
