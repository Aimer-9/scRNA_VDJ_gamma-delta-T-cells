# Dedicated descriptive comparison within MSH2_3; retain existing pooled comparisons.
save_msh2_same_sample_figures <- function(seurat_obj, control_label, sample_name,
    marker_features, effector_features, overwrite = FALSE) {
  levels <- c("Marker", control_label)
  colors <- setNames(c("#D62728", "#756BB1"), levels)
  metadata <- seurat_obj@meta.data
  metadata$MSH2_marker_group <- factor(as.character(metadata$MSH2_marker_group), levels = levels)
  counts <- table(metadata$MSH2_marker_group)
  summary <- metadata %>% group_by(MSH2_marker_group) %>%
    summarise(n_cells = n(), mean_score = mean(effector_activation_score, na.rm = TRUE),
      median_score = median(effector_activation_score, na.rm = TRUE), .groups = "drop")
  summary$sample_name <- sample_name
  summary$inference <- "Descriptive comparison within one sample; cells are not biological replicates"
  write.csv(summary, file.path(table_dir, "msh2_marker_same_sample_effector_score_summary.csv"), row.names = FALSE)
  score <- ggplot2::ggplot(metadata, ggplot2::aes(MSH2_marker_group, effector_activation_score, fill = MSH2_marker_group)) +
    ggplot2::geom_boxplot(width = .55, outlier.shape = NA) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = .15, height = 0, seed = 1234L), size = .4, alpha = .25) +
    ggplot2::scale_fill_manual(values = colors) +
    ggplot2::scale_x_discrete(labels = setNames(paste0(levels, "\n(n=", as.integer(counts[levels]), ")"), levels)) +
    ggplot2::theme_bw(base_size = 14) + ggplot2::theme(legend.position = "none") +
    ggplot2::labs(title = paste(sample_name, "marker CDR3δ versus other TRD sequences"),
      subtitle = "Vδ1 cells with recovered productive TRD; descriptive within-sample comparison",
      x = NULL, y = "Effector activation module score")
  save_plot(score, "msh2_marker_same_sample_effector_activation_score", 10, 6, overwrite = overwrite, fit = FALSE)
  dotplot <- plot_marker_gene_dotplot(seurat_obj, marker_features, group_order = levels)
  if (!is.null(dotplot)) save_plot(dotplot + ggplot2::labs(title = paste(sample_name, "marker versus non-marker Vδ1 cells")),
    "msh2_marker_same_sample_gene_dotplot", 10, max(6, length(marker_features) * .25 + 3), overwrite = overwrite, fit = FALSE)
  heatmap <- plot_marker_effector_gene_heatmap(seurat_obj, effector_features, group_order = levels)
  if (!is.null(heatmap)) save_plot(heatmap + ggplot2::labs(title = paste(sample_name, "effector-gene expression")),
    "msh2_marker_same_sample_effector_gene_heatmap", 8, max(6, length(effector_features) * .25 + 3), overwrite = overwrite, fit = FALSE)
  invisible(summary)
}
