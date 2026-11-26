plot_tcr_diversity_clonality <- function(metrics, show_stats = TRUE) {
  if (nrow(metrics) == 0) {
    return(ggplot() +
      theme_void() +
      labs(title = "TCR diversity and clonality: no data"))
  }

  plot_data <- metrics %>%
    select(
      group, sample_name, chain, total_cells, shannon, gini
    ) %>%
    pivot_longer(
      cols = c(shannon, gini),
      names_to = "metric",
      values_to = "value"
    ) %>%
    mutate(
      metric = factor(
        metric,
        levels = c("shannon", "gini"),
        labels = c("Diversity: Shannon index", "Clonality: Gini coefficient")
      )
    )

  stat_data <- tibble()

  if (show_stats && "Unexpanded" %in% as.character(plot_data$group)) {
    comparison_groups <- setdiff(as.character(na.omit(unique(plot_data$group))), "Unexpanded")
    unexpanded_comparisons <- map(comparison_groups, ~c("Unexpanded", .x))

    facet_ranges <- plot_data %>%
      group_by(metric, chain) %>%
      summarise(
        y_max = max(value, na.rm = TRUE),
        y_min = min(value, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      mutate(
        y_step = case_when(
          is.finite(y_max - y_min) & y_max > y_min ~ (y_max - y_min) * 0.12,
          is.finite(y_max) & y_max != 0 ~ abs(y_max) * 0.12,
          TRUE ~ 0.1
        )
      )

    if (length(unexpanded_comparisons) > 0) {
      stat_data <- compare_means(
        value ~ group,
        data = plot_data,
        group.by = c("metric", "chain"),
        comparisons = unexpanded_comparisons,
        method = "wilcox.test",
        method.args = list(exact = FALSE)
      ) %>%
        left_join(facet_ranges, by = c("metric", "chain")) %>%
        group_by(metric, chain) %>%
        arrange(match(group2, group_levels), .by_group = TRUE) %>%
        mutate(
          y.position = y_max + y_step * row_number(),
          p_label = if_else(p.signif == "ns", paste0("p=", p.format), p.signif)
        ) %>%
        ungroup()
    }
  }

  plot <- ggplot(plot_data, aes(x = group, y = value, fill = group)) +
    geom_boxplot(width = 0.65, outlier.shape = NA, alpha = 0.75, color = "grey25") +
    geom_point(
      aes(color = group),
      position = position_jitter(width = 0.18, height = 0),
      size = 1.8,
      alpha = 0.9
    ) +
    facet_grid(metric ~ chain, scales = "free_y") +
    scale_fill_manual(values = color_group, drop = FALSE) +
    scale_color_manual(values = color_group, drop = FALSE) +
    theme_bw() +
    theme(
      legend.position = "bottom",
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.background = element_rect(fill = "white"),
      panel.grid.minor = element_blank()
    ) +
    labs(
      title = "TCR diversity and clonality across condition groups",
      subtitle = "Each point is one sample within a condition group and chain",
      x = NULL,
      y = NULL,
      fill = "Group",
      color = "Group"
    )

  if (nrow(stat_data) > 0) {
    plot <- plot +
      stat_pvalue_manual(
        stat_data,
        label = "p_label",
        tip.length = 0.01,
        bracket.size = 0.3,
        size = 3
      )
  }

  plot
}
