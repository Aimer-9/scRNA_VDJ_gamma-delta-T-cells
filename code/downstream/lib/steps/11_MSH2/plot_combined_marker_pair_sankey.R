plot_combined_marker_pair_sankey <- function(marker_cdr3g_summary, top_cdr3g_cdr3d_summary, marker_cdr3, top_n = 10) {
  left_plot <- plot_marker_cdr3g_sankey(marker_cdr3g_summary, top_n = top_n)
  right_plot <- plot_top_cdr3g_to_cdr3d_sankey(top_cdr3g_cdr3d_summary, marker_cdr3 = marker_cdr3, top_n = top_n)
  if (is.null(left_plot) || is.null(right_plot)) {
    return(NULL)
  }

  top_cdr3g <- marker_cdr3g_summary %>%
    arrange(rank) %>%
    slice_head(n = 1) %>%
    pull(CDR3g)
  top_pair <- marker_cdr3g_summary %>%
    filter(CDR3g == top_cdr3g) %>%
    slice_head(n = 1)

  left_plot <- left_plot +
    labs(title = NULL, subtitle = NULL) +
    theme(
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.margin = margin(8, 8, 8, 8)
    )
  right_plot <- right_plot +
    labs(title = NULL, subtitle = NULL) +
    theme(
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.margin = margin(8, 8, 8, 8)
    )

  subtitle <- sprintf(
    "Left: CDR3γ partners of %s. Right: CDR3δ partners of the dominant CDR3γ %s. Dominant pair: n=%d (%.1f%%).",
    marker_cdr3,
    top_cdr3g,
    top_pair$n,
    top_pair$percent
  )

  left_plot / right_plot +
    plot_layout(heights = c(1, 1), guides = "collect") +
    plot_annotation(
      title = "MSH2-associated gamma-delta CDR3 pairing",
      subtitle = subtitle
    ) &
    theme(
      plot.background = element_rect(fill = "white", color = NA),
      plot.title = element_text(face = "bold", hjust = 0.5, size = 15, margin = margin(b = 4)),
      plot.subtitle = element_text(hjust = 0.5, color = "grey30", size = 10, margin = margin(b = 8))
    )
}
