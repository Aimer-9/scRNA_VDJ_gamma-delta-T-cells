# Implementation settings are supplied by 08_CDR3pairedSankey.Rmd.
run_analysis <- function() {
  dir.create(rds_dir, showWarnings = FALSE)

  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  all_annotation_included <- readRDS(included_annotation_rds)

  all_annotation_included <- normalise_annotation_levels(all_annotation_included)

  barcode_trgd_paired <- if (!rebuild_data && output_files_exist(paired_cdr3_rds)) {
    dplyr::select(readRDS(paired_cdr3_rds), barcode, TRD, TRG)
  } else make_paired_cdr3(all_annotation_included)

  paired_cell_fraction <- length(unique(barcode_trgd_paired$barcode))/length(unique(all_annotation_included$barcode))

  barcode_trgd_paired <- add_pair_metadata(barcode_trgd_paired, all_annotation_included)

  save_rds_if_missing(barcode_trgd_paired, paired_cdr3_rds, "paired TRD/TRG CDR3 RDS", overwrite = force_cdr3_paired_sankey)

  top_trgd_pair <- summarise_top_pairs(barcode_trgd_paired)

  plot_sankey_trdg_within_group <- plot_pair_sankey_within_group(top_trgd_pair)

  save_plot(plot_sankey_trdg_within_group, "sankey_TRDG_within_group", 18, 16, overwrite = force_cdr3_paired_sankey_plot,
      fit = FALSE)

  plot_sankey_trdg_among_group <- plot_pair_sankey_among_groups(top_trgd_pair)

  save_plot(plot_sankey_trdg_among_group, "sankey_TRDG_among_group", 16, 9, overwrite = force_cdr3_paired_sankey_plot)
}
