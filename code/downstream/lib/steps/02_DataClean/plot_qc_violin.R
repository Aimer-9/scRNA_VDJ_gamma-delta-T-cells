plot_qc_violin <- function(seurat_obj, title) {
  VlnPlot2(seurat_obj,
    features = qc_features,
    group.by = "sample_name",
    nrow = 2,
    ncol = 2,
    pt = FALSE,
    cols = color_sample_name
  ) +
    labs(title = title) &
    theme(
      axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1),
      axis.ticks.x = element_line()
    )
}
