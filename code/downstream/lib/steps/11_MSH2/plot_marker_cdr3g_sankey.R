plot_marker_cdr3g_sankey <- function(marker_cdr3g_summary, top_n = 10) {
  if (nrow(marker_cdr3g_summary) == 0) {
    return(NULL)
  }
  target_cdr3d <- unique(marker_cdr3g_summary$CDR3d)
  top_cdr3g <- marker_cdr3g_summary %>%
    slice_head(n = top_n) %>%
    pull(CDR3g)

  plot_counts <- marker_cdr3g_summary %>%
    mutate(CDR3g_plot = if_else(CDR3g %in% top_cdr3g, CDR3g, "Other CDR3γ")) %>%
    group_by(CDR3g_plot) %>%
    summarise(n = sum(n), .groups = "drop") %>%
    mutate(
      CDR3g_plot = factor(CDR3g_plot, levels = c(top_cdr3g, "Other CDR3γ")),
      percent = n / sum(n) * 100
    ) %>%
    arrange(CDR3g_plot) %>%
    filter(n > 0) %>%
    mutate(
      left_ymin = lag(cumsum(n), default = 0),
      left_ymax = cumsum(n),
      right_ymin = left_ymin,
      right_ymax = left_ymax,
      label_y = (left_ymin + left_ymax) / 2,
      label = sprintf("%s\nn=%d (%.1f%%)", as.character(CDR3g_plot), n, percent)
    )

  label_data <- plot_counts %>%
    mutate(label_plot_y = spread_sankey_label_positions(
      label_y, sum(plot_counts$n), min_gap = sum(plot_counts$n) * 0.07
    ))

  smoothstep <- function(x) {
    3 * x^2 - 2 * x^3
  }
  make_ribbon <- function(row, steps = 80) {
    x <- seq(0, 1, length.out = steps)
    s <- smoothstep(x)
    upper <- tibble(x = x, y = (1 - s) * row$left_ymax + s * row$right_ymax)
    lower <- tibble(x = rev(x), y = rev((1 - s) * row$left_ymin + s * row$right_ymin))
    bind_rows(upper, lower) %>%
      mutate(CDR3g_plot = row$CDR3g_plot)
  }

  ribbon_data <- bind_rows(lapply(seq_len(nrow(plot_counts)), function(i) make_ribbon(plot_counts[i, ])))
  node_width <- 0.045
  left_nodes <- plot_counts %>%
    transmute(
      xmin = -node_width,
      xmax = node_width,
      ymin = left_ymin,
      ymax = left_ymax,
      CDR3g_plot
    )
  right_node <- tibble(
    xmin = 1 - node_width,
    xmax = 1 + node_width,
    ymin = 0,
    ymax = sum(plot_counts$n),
    label_y = sum(plot_counts$n) / 2,
    label = sprintf("%s\nn=%d", target_cdr3d, sum(plot_counts$n))
  )
  fill_values <- c(
    "#4E79A7", "#F28E2B", "#59A14F", "#E15759", "#76B7B2",
    "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F", "#BAB0AC",
    "grey80"
  )
  names(fill_values) <- levels(plot_counts$CDR3g_plot)

  ggplot() +
    geom_polygon(
      data = ribbon_data,
      aes(x = x, y = y, group = CDR3g_plot, fill = CDR3g_plot),
      alpha = 0.72,
      color = NA
    ) +
    geom_rect(
      data = left_nodes,
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = CDR3g_plot),
      color = "white",
      linewidth = 0.35
    ) +
    geom_rect(
      data = right_node,
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
      fill = "#3B3B3B",
      color = "white",
      linewidth = 0.35
    ) +
    geom_segment(
      data = label_data,
      aes(x = -0.05, xend = -0.32, y = label_y, yend = label_plot_y),
      linewidth = 0.25,
      color = "grey55"
    ) +
    geom_text(
      data = label_data,
      aes(x = -0.34, y = label_plot_y, label = label),
      hjust = 1,
      size = 4.23,
      lineheight = 0.9
    ) +
    geom_text(
      data = right_node,
      aes(x = 1.08, y = label_y, label = label),
      hjust = 0,
      size = 4.23,
      lineheight = 0.9
    ) +
    annotate("text", x = 0, y = sum(plot_counts$n) * 1.04, label = "CDR3γ", fontface = "bold", size = 4.23) +
    annotate("text", x = 1, y = sum(plot_counts$n) * 1.04, label = "CDR3δ", fontface = "bold", size = 4.23) +
    scale_fill_manual(values = fill_values, drop = FALSE) +
    scale_x_continuous(limits = c(-2.5, 1.78), expand = expansion(mult = c(0.01, 0.01))) +
    scale_y_continuous(expand = expansion(mult = c(0.01, 0.08))) +
    labs(
      title = "Paired CDR3γ sequences to dominant MSH2 CDR3δ",
      subtitle = sprintf("Top %d CDR3γ sequences paired with %s in MSH2 marker cells", top_n, target_cdr3d)
    ) +
    theme_void(base_size = 11) +
    theme(
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      legend.position = "none",
      plot.title = element_text(face = "bold", hjust = 0.5, margin = margin(b = 4)),
      plot.subtitle = element_text(hjust = 0.5, color = "grey30", margin = margin(b = 10)),
      plot.margin = margin(12, 18, 12, 18)
    )
}
