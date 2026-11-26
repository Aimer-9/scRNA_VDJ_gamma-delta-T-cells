# Implementation settings are supplied by 03_ClusterFiltering.Rmd.
redraw_saved_outputs <- function() {
  if (redraw_figures && file.exists(filter_stats_file))
    write_filter_stats(read.csv(filter_stats_file, stringsAsFactors = FALSE), filter_stats_file,
      save_plot = save_plot)

  all_seurat_2 <- readRDS(file.path(rds_dir, "all_seurat_2_clustered.rds"))

  if (redraw_figures) {
    save_all_seurat_2_filter_diagnostics(all_seurat_2)
  }

  if (rebuild_markers) {
    find_markers_if_missing(all_seurat_2, first_filter_cluster_column, seurat_marker_file)
  }

  rm(all_seurat_2)

  gc()

  all_seurat_3 <- readRDS(seurat_3_rds)

  if (redraw_figures) save_all_seurat_3_filter_diagnostics(all_seurat_3)

  if (rebuild_markers) {
    find_markers_if_missing(all_seurat_3, second_filter_cluster_column, seurat_3_marker_file)
  }
}
