# Implementation settings are supplied by 01_ReadData.Rmd.
redraw_saved_outputs <- function() {
  if (redraw_figures && file.exists(filter_stats_file))
    write_filter_stats(read.csv(filter_stats_file, stringsAsFactors = FALSE), filter_stats_file,
      save_plot = save_plot)

  # Complete checkpoints + rebuild_data=FALSE: redraw from saved pre-filter
  # RNA and pre-productivity VDJ annotations, without running SoupX or merging.
  # Do not use the productive-only VDJ RDS to calculate contig productivity.
  all_annotation <- readRDS(preproductive_annotation_rds)

  all_seurat <- readRDS(seurat_before_filtering_rds)

  annotation_summary <- save_productive_recovery_figures(
    all_annotation, all_seurat@meta.data, table_dir, overwrite = force_read_data_plot,
    group_colors = color_group, recovery_colors = color_palette_contig)

}
