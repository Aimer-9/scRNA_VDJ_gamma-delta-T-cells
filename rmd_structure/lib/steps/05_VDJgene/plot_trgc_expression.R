plot_trgc_expression <- function(seurat_obj) {
  plot <- SeuratExtend::VlnPlot2(
    subset(seurat_obj, cells = colnames(seurat_obj)[seurat_obj$group %in% trgc_expression_groups]),
    group.by = "group", features = c("TRGC1", "TRGC2"), assay = "RNA", slot = "data",
    pt = FALSE, nrow = 2, cols = NULL, load.cols = FALSE, stat.method = "wilcox.test")
  plot + ggplot2::scale_fill_manual(values = color_group) +
    ggplot2::facet_wrap(~feature, nrow = 2, scales = "free_y",
      labeller = ggplot2::labeller(feature = format_vdj_segment_labels)) +
    ggplot2::ylab("Normalized RNA expression")
}
