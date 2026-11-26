save_final_cell_annotation_outputs <- function(seurat_obj, annotation = NULL, save_final_rds = TRUE) {
  # Final plots can be refreshed from the annotated RDS without repeating the
  # filtering steps. Refresh the cluster-to-cell-type map and reuse other metadata.
  seurat_obj$group <- factor(normalise_group_values(seurat_obj$group), levels = group_levels)
  seurat_obj$sample_name <- factor(normalise_sample_name_values(seurat_obj$sample_name), levels = sample_name_levels)
  seurat_obj <- refresh_cell_annotation(seurat_obj)
  save_trdv_expression_violins(seurat_obj)

  if (!in_character_set("Phase", colnames(seurat_obj@meta.data))) {
    seurat_obj <- CellCycleScoring(seurat_obj,
      s.features = cc.genes$s.genes,
      g2m.features = cc.genes$g2m.genes,
      set.ident = TRUE
    )
  }
  seurat_obj@meta.data$Phase <- factor(get_metadata_vector(seurat_obj, "Phase"), levels = names(color_cellcycle))
  umap_cellcycle <- make_umap_plot(seurat_obj, "Phase", cols = color_cellcycle)
  save_plot(umap_cellcycle, "all_seurat_4_umap_cellcycle", 10, 10, overwrite = force_cell_annotation_plot)

  umap_celltype <- make_umap_plot(seurat_obj, "cell_type", cols = color_celltype)
  save_plot(umap_celltype, "all_seurat_4_umap_celltype", 10, 10, overwrite = force_cell_annotation_plot)

  save_marker_feature_plot(
    seurat_obj,
    cd4_cd8_t_cell_markers,
    "CD4/CD8 T-cell marker expression on annotated UMAP",
    "all_seurat_4_cd4_cd8_t_cell_marker_umap",
    16,
    16,
    ncol = 4
  )

  celltype_distr <- ClusterDistrBar(
    origin = factor(get_metadata_vector(seurat_obj, "sample_name"), levels = sample_name_levels),
    cluster = get_metadata_vector(seurat_obj, "cell_type"),
    cols = color_celltype
  )
  save_plot(celltype_distr, "celltype_distr", 10, 5, overwrite = force_cell_annotation_plot)

  qc_violin_plot <- VlnPlot2(seurat_obj,
    group.by = "cell_type",
    features = qc_features,
    nrow = 2,
    ncol = 2,
    pt = FALSE,
    cols = color_celltype
  ) +
    labs(title = "QC Metrics Violin Plot by Cell Type") &
    theme(
      axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1),
      axis.ticks.x = element_line()
    )
  save_plot(qc_violin_plot, "qc_violin_plot_celltype", 12, 8, overwrite = force_cell_annotation_plot)


  dotplot_celltype <- DotPlot2(seurat_obj,
    group.by = "cell_type",
    features = grouped_features,
    show_grid = FALSE, flip = TRUE
  ) &
    theme(
      axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1, size = 12),
      axis.text.x.bottom = element_text(angle = 60, hjust = 1, vjust = 1, size = 12),
      strip.text = element_text(size = 12)
    )
  save_plot(dotplot_celltype, "dotplot_celltype", 16, 7, overwrite = force_cell_annotation_plot)

  if (save_final_rds) {
    save_rds_if_missing(
      seurat_obj,
      seurat_celltype_rds,
      "annotated Seurat RDS",
      overwrite = force_cell_annotation
    )
  }
  invisible(seurat_obj)
}
