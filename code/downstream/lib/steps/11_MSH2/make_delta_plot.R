make_delta_plot <- function(delta_table, top_n = 10) {
  if (nrow(delta_table) == 0) {
    return(NULL)
  }
  plot_data <- delta_table %>%
    slice_max(order_by = abs_delta, n = top_n, with_ties = FALSE) %>%
    mutate(
      pathway_label = str_replace(pathway, "^HALLMARK_", ""),
      pathway_label = factor(pathway_label, levels = pathway_label[order(delta)])
    )

  ggplot(plot_data, aes(x = delta, y = pathway_label, color = higher_in)) +
    geom_vline(xintercept = 0, color = "grey65", linewidth = 0.4) +
    geom_segment(aes(x = 0, xend = delta, yend = pathway_label), linewidth = 0.8) +
    geom_point(size = 2.6) +
    scale_color_manual(values = marker_colors, drop = FALSE) +
    theme_test() +
    theme(axis.title.y = element_blank()) +
    labs(
      x = paste0("Mean AUCell delta: ", unique(delta_table$ident_1), " - ", unique(delta_table$ident_2)),
      color = "Higher in",
      title = paste(unique(delta_table$ident_1), "vs", unique(delta_table$ident_2))
    )
}
