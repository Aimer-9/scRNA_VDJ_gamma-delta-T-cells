plot_marker_effector_gene_heatmap <- function(seurat_obj, features, group_order = marker_levels) {
  features <- intersect(features, rownames(seurat_obj))
  if (length(features) == 0) {
    return(NULL)
  }
  expression_data <- FetchData(seurat_obj, vars = c("MSH2_marker_group", features)) %>%
    as_tibble() %>%
    filter(!is.na(MSH2_marker_group)) %>%
    mutate(MSH2_marker_group = factor(as.character(MSH2_marker_group), levels = group_order))
  if (nrow(expression_data) == 0) {
    return(NULL)
  }
  heatmap_data <- expression_data %>%
    pivot_longer(cols = all_of(features), names_to = "gene", values_to = "expression") %>%
    group_by(MSH2_marker_group, gene) %>%
    dplyr::summarise(mean_expression = mean(expression, na.rm = TRUE), .groups = "drop") %>%
    group_by(gene) %>%
    mutate(scaled_expression = as.numeric(scale(mean_expression))) %>%
    ungroup() %>%
    left_join(vd1_marker_gene_classes %>% select(gene_class, gene), by = "gene") %>%
    mutate(
      scaled_expression = ifelse(is.na(scaled_expression), 0, scaled_expression),
      gene_class = ifelse(is.na(gene_class), "Other", as.character(gene_class)),
      gene_class = factor(gene_class, levels = c(levels(vd1_marker_gene_classes$gene_class), "Other")),
      gene = factor(gene, levels = rev(features))
    )

  ggplot(heatmap_data, aes(x = MSH2_marker_group, y = gene, fill = scaled_expression)) +
    geom_tile(color = "white", linewidth = 0.4) +
    facet_grid(
      gene_class ~ ., scales = "free_y", space = "free_y", switch = "y",
      labeller = labeller(gene_class = label_wrap_gen(width = 14))
    ) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, name = "Scaled\nmean") +
    theme_test() +
    theme(
      axis.title = element_blank(),
      strip.background = element_blank(),
      strip.placement = "outside",
      strip.text.y.left = element_text(angle = 0, size = 12)
    ) +
    labs(title = "Grouped effector-gene expression pattern across Vd1 marker groups")
}
