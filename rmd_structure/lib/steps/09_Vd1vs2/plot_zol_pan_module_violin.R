plot_zol_pan_module_violin <- function(seurat_obj) {
  score_columns <- paste0("zol_pan_", names(zol_pan_module_gene_sets), "_score")
  scores <- seurat_obj@meta.data %>% rownames_to_column("cell_id") %>% as_tibble() %>%
    select(cell_id, cell_type, all_of(score_columns)) %>%
    pivot_longer(cols = all_of(score_columns), names_to = "module", values_to = "score") %>%
    mutate(
      module = str_remove(str_remove(module, "^zol_pan_"), "_score$"),
      cell_type = factor(as.character(cell_type), levels = zol_pan_module_cell_types)
    )
  comparisons <- Filter(function(pair) all(pair %in% unique(as.character(scores$cell_type))), zol_pan_module_comparisons)
  ggplot(scores, aes(cell_type, score, fill = cell_type)) +
    geom_violin(scale = "width", trim = TRUE) + geom_boxplot(width = 0.08, outlier.shape = NA) +
    stat_compare_means(comparisons = comparisons, method = "wilcox.test", label = "p.signif", hide.ns = FALSE, bracket.size = 0.3, size = 4.23,
      step.increase = 0.12) +
    facet_wrap(~module, scales = "free_y", ncol = 3) + scale_fill_manual(values = color_celltype, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    theme_test() + theme(strip.background = element_blank(),
      axis.title.x = element_blank(), axis.text.x = element_text(angle = 25, hjust = 1)) +
    labs(y = "Module score", title = "ZOL/PAN effector Vd2 functional module scores")
}
