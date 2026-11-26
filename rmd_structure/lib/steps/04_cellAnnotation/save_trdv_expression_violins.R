# Read retained RNA expression, including zero-expression cells and TCR genes.
save_trdv_expression_violins <- function(seurat_obj) {
  genes <- intersect(trdv_violin_features, rownames(seurat_obj[["RNA"]]))
  missing <- setdiff(trdv_violin_features, genes)
  if (length(missing)) message("[VIOLIN] Missing RNA genes: ", paste(missing, collapse = ", "))
  if (!length(genes)) return(invisible(character()))
  missing_groups <- setdiff(trdv_violin_group_columns, colnames(seurat_obj@meta.data))
  if (length(missing_groups)) stop("Missing TRDV violin grouping columns: ", paste(missing_groups, collapse = ", "))
  seurat_obj <- join_assay_layers_if_needed(seurat_obj, assay = "RNA")
  filenames <- character()
  for (column in trdv_violin_group_columns) {
    groups <- levels(droplevels(factor(seurat_obj@meta.data[[column]])))
    colors <- if (column == "cell_type") color_celltype[groups] else
      stats::setNames(grDevices::hcl.colors(length(groups), "Dark 3"), groups)
    colors[is.na(colors)] <- "#BDBDBD"
    # NULL disables package preset lookup; explicit colors keep cell-type colors shared.
    plot <- SeuratExtend::VlnPlot2(seurat_obj, features = genes, group.by = column,
      assay = "RNA", slot = "data", cols = NULL, load.cols = FALSE,
      ncol = 1, nrow = length(genes), pt = FALSE, box = TRUE, hide.outlier = TRUE,
      angle = 60, hjust = 1, vjust = 1) +
      ggplot2::scale_fill_manual(values = colors, guide = "none") +
      ggplot2::labs(x = NULL, y = "Normalized RNA expression",
        title = paste("TRDV1/TRDV2 expression by", column)) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, vjust = 1),
        legend.position = "none")
    suffix <- if (column == "cell_type") "celltype" else paste0("cluster_res_",
      gsub(".", "_", sub("RNA_snn_res.", "", column, fixed = TRUE), fixed = TRUE))
    filename <- paste0("all_seurat_4_TRDV1_TRDV2_expression_violin_", suffix)
    save_plot(plot, filename, max(12, length(groups) * 0.55 + 4), 9,
      overwrite = force_cell_annotation_plot, fit = FALSE)
    filenames <- c(filenames, filename)
  }
  invisible(filenames)
}
