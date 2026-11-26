# Implementation settings are supplied by 04_cellAnnotation.Rmd.
redraw_saved_outputs <- function() {
  object <- readRDS(seurat_celltype_rds)

  object <- ensure_annotation_resolutions(object, cluster_resolutions, cluster_dims, downstream_seed,
    checkpoint = seurat_celltype_rds)
  object <- refresh_cell_annotation(object, checkpoint = seurat_celltype_rds)

  annotation <- readRDS(vdj_stat_rds)

  if (redraw_figures) {
    save_group_sample_umaps(object, "all_seurat_4")
    save_cluster_umaps(object, "all_seurat_4")
    save_cluster_marker_dotplots(object, "all_seurat_4")
  }

  if (rebuild_markers) find_markers_if_missing(object, annotation_resolution, seurat_4_marker_file)

  if (redraw_figures) save_final_cell_annotation_outputs(object, annotation, save_final_rds = FALSE)
}
