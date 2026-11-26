plot_retained_module_violin <- function(seurat_obj, group_column = "sample_name") {
  if (!group_column %in% c("sample_name", "cell_type"))
    stop("Module violin grouping must be sample_name or cell_type")
  score_columns <- paste0(names(retained_module_gene_sets), "_score")
  scores <- seurat_obj@meta.data %>% rownames_to_column("cell_id") %>% as_tibble() %>%
    select(cell_id, all_of(group_column), all_of(score_columns)) %>%
    pivot_longer(cols = all_of(score_columns), names_to = "module", values_to = "score") %>%
    mutate(module = str_remove(module, "_score$"))
  group_order <- if (group_column == "sample_name") sample_name_levels else cell_type_levels
  palette <- if (group_column == "sample_name") color_sample_name else color_celltype
  scores[[group_column]] <- factor(as.character(scores[[group_column]]), levels = group_order)
  scores <- scores[!is.na(scores[[group_column]]), , drop = FALSE]
  ggplot(scores, aes(.data[[group_column]], score, fill = .data[[group_column]])) +
    geom_violin(scale = "width", trim = TRUE) + geom_boxplot(width = 0.08, outlier.shape = NA) +
    facet_wrap(~module, scales = "free_y", ncol = 2) +
    scale_fill_manual(values = palette, drop = TRUE) +
    theme_test() +
    theme(
      axis.title.x = element_blank(),
      axis.text.x = element_text(angle = 60, hjust = 1),
      axis.ticks.x = element_blank(),
      legend.position = "none"
    ) +
    labs(y = "Module score", title = paste("Functional module scores by",
      if (group_column == "sample_name") "sample" else "cell type", "in Vd1/Vd2 cells"))
}
