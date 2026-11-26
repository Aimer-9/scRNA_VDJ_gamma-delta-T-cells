# Implementation settings are supplied by 09_Vd1vs2.Rmd.
run_analysis <- function() {
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  dir.create(table_dir, showWarnings = FALSE)

  all_seurat_celltype <- read_rds_checked(seurat_celltype_rds, "annotated Seurat RDS")

  all_seurat_celltype <- normalise_metadata_levels(all_seurat_celltype)

  # Cell-cycle composition of final annotated cells; Phase is assigned in step 4.
  cycle_stats <- summarise_celltype_cellcycle(all_seurat_celltype@meta.data)
  cycle_sample_stats <- summarise_celltype_cellcycle(all_seurat_celltype@meta.data, by_sample = TRUE)
  utils::write.csv(cycle_stats, file.path(table_dir, "cellcycle_celltype_phase_counts.csv"), row.names = FALSE)
  utils::write.csv(cycle_sample_stats, file.path(table_dir, "cellcycle_celltype_phase_counts_by_sample.csv"), row.names = FALSE)
  save_plot(plot_celltype_cellcycle_proportions(cycle_stats, "cell_type"),
    "cellcycle_phase_percent_by_celltype", 12, 8, overwrite = force_vd1_vs_vd2_plot)
  save_plot(plot_celltype_cellcycle_proportions(cycle_stats, "Phase"),
    "cellcycle_celltype_percent_by_phase", 12, 8, overwrite = force_vd1_vs_vd2_plot)

  save_energy_metabolism_dotplot(
    all_seurat_celltype,
    gene_sets = energy_metabolism_gene_sets,
    assay = energy_metabolism_assay
  )

  all_seurat_celltype <- run_hallmark_scoring(all_seurat_celltype)

  hallmark_scores <- get_hallmark_scores(all_seurat_celltype)

  hallmark_celltype_stats <- make_hallmark_celltype_stats(hallmark_scores, all_seurat_celltype)

  hallmark_celltype_heatmaps <- make_hallmark_celltype_heatmap(hallmark_celltype_stats)

  save_heatmap(hallmark_celltype_heatmaps, "vd1_vd2_hallmark_celltype_heatmap", 6.27, max(9.69, nrow(hallmark_celltype_stats) *
      0.25), overwrite = force_vd1_vs_vd2_plot, orientation = "portrait", fit = FALSE)

  selected_hallmark_celltype_heatmap <- make_hallmark_celltype_heatmap(hallmark_celltype_stats, pathways = selected_hallmark_pathways)

  save_heatmap(selected_hallmark_celltype_heatmap, "selected_hallmark_pathways_all_celltypes_heatmap",
      9.69, 6.27, overwrite = force_vd1_vs_vd2_plot, orientation = "landscape")

  save_hallmark_pseudobulk(hallmark_scores, all_seurat_celltype,
    "vd1_vd2_hallmark_celltype_heatmap", min_cells = hallmark_pseudobulk_min_cells,
    overwrite = force_vd1_vs_vd2_plot)

  save_hallmark_pseudobulk(hallmark_scores, all_seurat_celltype,
    "selected_hallmark_pathways_all_celltypes_heatmap", pathways = selected_hallmark_pathways,
    min_cells = hallmark_pseudobulk_min_cells, overwrite = force_vd1_vs_vd2_plot)

  waterfall_plots <- save_waterfall_plots(hallmark_scores, all_seurat_celltype, vd1_vd2_comparisons)

  retained_vd1_vd2_obj <- subset_retained_vd1_vd2(all_seurat_celltype)

  save_plot(plot_retained_pairwise_marker_dotplot(all_seurat_celltype), "vd1_vd2_pairwise_marker_dotplot",
      10, max(8, length(retained_marker_genes) * 0.25), overwrite = force_vd1_vs_vd2_plot, orientation = "landscape",
      fit = FALSE)

  save_plot(plot_curated_marker_dotplot(retained_vd1_vd2_obj), "vd1_vd2_curated_marker_dotplot", 12, max(9,
      length(retained_marker_genes) * 0.25), overwrite = force_vd1_vs_vd2_plot, orientation = "landscape",
      fit = FALSE)

  save_plot(plot_retained_trdv_violin(all_seurat_celltype), "vd1_vd2_TRDV1_TRDV2_expression_violin", 10,
      6, overwrite = force_vd1_vs_vd2_plot)

  retained_vd1_vd2_obj <- add_retained_module_scores(retained_vd1_vd2_obj)

  save_plot(plot_retained_module_violin(retained_vd1_vd2_obj), "vd1_vd2_module_score_violin", 16, 10, overwrite = force_vd1_vs_vd2_plot)

  # Reuse the same per-cell module scores; also summarize their distributions by cell type.
  save_plot(plot_retained_module_violin(retained_vd1_vd2_obj, group_column = "cell_type"),
    "vd1_vd2_module_score_violin_celltype", 16, 10, overwrite = force_vd1_vs_vd2_plot)

  zol_pan_cells <- rownames(all_seurat_celltype@meta.data)[as.character(all_seurat_celltype$cell_type) %in%
      zol_pan_module_cell_types]

  if (length(zol_pan_cells)) {
      zol_pan_obj <- subset(all_seurat_celltype, cells = zol_pan_cells)
      save_zol_pan_module_dotplot(zol_pan_obj, gene_sets = zol_pan_module_gene_sets,
        assay = zol_pan_module_assay)
      zol_pan_obj <- add_zol_pan_module_scores(zol_pan_obj)
      save_plot(plot_zol_pan_module_violin(zol_pan_obj), "zol_pan_effector_vd2_module_score_violin", 16,
          10, overwrite = force_vd1_vs_vd2_plot)
  } else {
      message("[SKIP] No configured ZOL/PAN Vd2 states found for module dotplot/violin.")
  }
}
