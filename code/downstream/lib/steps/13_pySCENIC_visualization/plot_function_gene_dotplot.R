plot_function_gene_dotplot <- function(
  expression_summary,
  seurat_obj,
  cells,
  states = zol_foxp3_vd2_states,
  gene_sets = zol_foxp3_function_gene_sets
) {
  if (nrow(expression_summary) == 0L) {
    return(NULL)
  }
  function_levels <- names(gene_sets)
  gene_levels <- rev(unlist(gene_sets[function_levels], use.names = FALSE))
  gene_levels <- gene_levels[gene_levels %in% expression_summary$gene]
  plot_data <- expression_summary %>%
    mutate(
      group = factor(group, levels = states),
      function_group = factor(function_group, levels = function_levels),
      gene = factor(gene, levels = gene_levels)
    )
  ggplot(plot_data, aes(group, gene)) +
    geom_point(aes(size = percent_expressing, color = mean_expression)) +
    facet_grid(function_group ~ ., scales = "free_y", space = "free_y") +
    scale_color_viridis_c(option = "plasma") +
    scale_size(range = c(0.8, 6.5), limits = c(0, 100)) +
    theme_bw() +
    theme(
      axis.title = element_blank(),
      axis.text.x = element_text(angle = 35, hjust = 1),
      strip.text.y = element_text(angle = 0, hjust = 0),
      panel.spacing.y = unit(0.08, "in"),
      panel.grid = element_line(linewidth = 0.2, color = "grey90")
    ) +
    labs(
      title = "FOXP3-related function-gene expression across Vd2 states",
      color = "Mean expression",
      size = "% expressing"
    )
}
