# Implementation settings are supplied by 07_CDR3betweenSamples.Rmd.
run_analysis <- function() {
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

  all_seurat_celltype <- readRDS(seurat_celltype_rds)

  all_annotation_included <- readRDS(included_annotation_rds)

  normalised <- normalise_metadata_levels(all_seurat_celltype, all_annotation_included)

  all_seurat_celltype <- normalised$seurat

  all_annotation_included <- normalised$annotation

  rm(normalised)

  # Directional percentages relative to the pooled detected Unexpanded repertoire.
  baseline_paired_overlap <- save_baseline_paired_overlap(all_annotation_included,
    all_seurat_celltype[[]], baseline = paired_baseline_group,
    cultures = paired_baseline_cultures, colors = paired_baseline_bar_colors,
    overwrite = force_cdr3_between_samples_plot)

  save_selected_baseline_paired_overlap(baseline_paired_overlap,
    cultures_by_lineage = paired_baseline_selected_cultures, colors = paired_baseline_bar_colors,
    overwrite = force_cdr3_between_samples_plot)

  # Directional overlap: shared/top-N(A) and shared/top-N(B) in split cells.
  shared_cdr3_samples_percent <- save_directional_cdr3_sharing(
    all_annotation_included, overwrite = force_cdr3_between_samples_plot)

  # Additional paired-clone sharing views, restricted to final annotated cells.
  paired_clonotype_sharing <- save_paired_clonotype_sharing(
    all_annotation_included, all_seurat_celltype[[]],
    max_clonotypes = paired_heatmap_max_clonotypes,
    min_shared_sets = paired_heatmap_min_shared_sets,
    max_intersections = paired_upset_max_intersections,
    by_lineage = paired_sharing_by_lineage,
    overwrite = force_cdr3_between_samples_plot)

  shared_cdr3_cell_type <- run_shared_cdr3_heatmaps(all_annotation_included, group_column = "cell_type",
      group_levels = cell_type_levels, filename = "shared_cdr3_between_cell_type", cell_size_mm = 14, width = 9.69,
      height = 6.27, cell_number_font_size = 12, row_name_font_size = 12, title_font_size = 14)

  shared_cdr3_samples <- run_shared_cdr3_heatmaps(all_annotation_included, group_column = "sample_name",
      group_levels = sample_name_levels, filename = "shared_cdr3_between_samples", cell_size_mm = 6, width = 9.69,
      height = 6.27, cell_number_font_size = 12, row_name_font_size = 12, title_font_size = 12)
}
