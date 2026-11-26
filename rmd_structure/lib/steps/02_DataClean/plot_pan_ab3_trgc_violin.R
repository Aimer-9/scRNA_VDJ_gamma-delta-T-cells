plot_pan_ab3_trgc_violin <- function(seurat_obj, max_percent_mt = 20,
    features = c("TRGC1", "TRGC2"), comparison_groups = c("AB3", "PAN")) {
  trgc_features <- features
  missing_features <- setdiff(trgc_features, rownames(seurat_obj))
  if (length(missing_features) > 0) {
    stop("Missing TRGC feature(s) required for PAN/AB3 violin plot: ",
      paste(missing_features, collapse = ", "),
      call. = FALSE
    )
  }

  # Input is all_seurat_1: mitochondrial QC and receptor-presence filtering are complete.
  # Do not require positive TRGC expression or apply the later maximum-chain rule.
  comparison_obj <- subset(seurat_obj, cells = colnames(seurat_obj)[as.character(seurat_obj$group) %in% comparison_groups])
  comparison_obj$group <- factor(comparison_obj$group, levels = comparison_groups)
  # Normalize all RNA genes in this comparison copy; retain zero TRGC expression.
  DefaultAssay(comparison_obj) <- "RNA"
  comparison_obj <- JoinLayers(comparison_obj, assay = "RNA")
  comparison_obj <- NormalizeData(comparison_obj, assay = "RNA", verbose = FALSE)
  VlnPlot2(
    comparison_obj,
    features = trgc_features,
    group.by = "group",
    nrow = 1,
    pt = FALSE,
    cols = color_group,
    stat.method = "wilcox.test"
  ) +
    labs(
      title = "TRGC1 and TRGC2 expression: AB3 versus PAN",
      subtitle = paste0("After percent.mt <= ", max_percent_mt, "% and TRD > 0 | TRG > 0; before chain-count filtering"),
      y = "Normalized expression"
    )
}
