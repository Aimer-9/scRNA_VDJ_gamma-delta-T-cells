# Implementation settings are supplied by 05_VDJgene.Rmd.
run_analysis <- function() {
  dir.create(rds_dir, showWarnings = FALSE)

  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  all_annotation_filter <- readRDS(vdj_annotation_rds)

  annotation_stat <- readRDS(vdj_stat_rds)

  all_seurat_celltype <- readRDS(seurat_celltype_rds)

  all_seurat_celltype <- normalise_metadata_levels(all_seurat_celltype)

  plot_vln_gc <- plot_trgc_expression(all_seurat_celltype)

  save_plot(plot_vln_gc, "VDJ_vln_GC", 8, 6, overwrite = force_vdj_gene_plot)

  all_annotation_included <- if (!rebuild_data && output_files_exist(included_annotation_rds)) {
    readRDS(included_annotation_rds)
  } else add_celltype_to_annotation(all_annotation_filter, all_seurat_celltype)

  save_rds_if_missing(all_annotation_included, included_annotation_rds, "included annotation RDS", overwrite = force_vdj_gene)

  stat_ntrdg_percell <- summarise_trdg_per_cell(all_annotation_included)

  plot_ntrdg_percell <- plot_trdg_per_cell(stat_ntrdg_percell)

  save_plot(plot_ntrdg_percell, "VDJ_nTRDG_percell", 8, 6, overwrite = force_vdj_gene_plot)

  stat_vj_gene_distribution <- summarise_vj_gene_distribution(all_annotation_included)

  plot_trd_vj_gene_distribution <- plot_vj_gene_distribution(stat_vj_gene_distribution, "TRD", "δ V–J gene distribution")

  plot_trg_vj_gene_distribution <- plot_vj_gene_distribution(stat_vj_gene_distribution, "TRG", "γ V–J gene distribution")

  save_plot(plot_trd_vj_gene_distribution, "VDJ_TRD_VDJ_gene_distribution", vdj_vj_plot_width, vdj_vj_plot_height, overwrite = force_vdj_gene_plot)

  save_plot(plot_trg_vj_gene_distribution, "VDJ_TRG_VDJ_gene_distribution", vdj_vj_plot_width, vdj_vj_plot_height, overwrite = force_vdj_gene_plot)

  stat_jc_gene_distribution <- summarise_jc_gene_distribution(all_annotation_included)

  plot_trg_jc_gene_distribution <- plot_trg_jc_gene_distribution(stat_jc_gene_distribution)

  save_plot(plot_trg_jc_gene_distribution, "VDJ_TRG_JC_gene_distribution", vdj_jc_plot_width, vdj_jc_plot_height, overwrite = force_vdj_gene_plot)

  combined_plots <- (plot_ntrdg_percell/plot_trd_vj_gene_distribution/plot_trg_vj_gene_distribution/plot_trg_jc_gene_distribution) +
      plot_layout(guides = "collect") & theme(legend.position = "bottom", legend.box = "vertical")

  save_plot(combined_plots, "VDJ_combined_plots", 8, 12, overwrite = force_vdj_gene_plot, orientation = "portrait")
}
