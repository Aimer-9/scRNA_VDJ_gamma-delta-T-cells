# Implementation settings are supplied by 04_cellAnnotation.Rmd.
run_analysis <- function() {
  dir.create(rds_dir, showWarnings = FALSE)

  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  dir.create(table_dir, showWarnings = FALSE)

  if (!output_files_exist(seurat_4_rds)) {
      stop("Missing cluster-filtered Seurat RDS: ", seurat_4_rds, ". Run step 3 first.", call. = FALSE)
  }

  all_seurat_4 <- readRDS(seurat_4_rds)

  all_seurat_4 <- ensure_annotation_resolutions(all_seurat_4, cluster_resolutions, cluster_dims, downstream_seed)

  annotation_stat <- readRDS(vdj_stat_rds)

  save_group_sample_umaps(all_seurat_4, "all_seurat_4")

  save_cluster_umaps(all_seurat_4, "all_seurat_4")
  save_cluster_marker_dotplots(all_seurat_4, "all_seurat_4")

  find_markers_if_missing(all_seurat_4, annotation_resolution, seurat_4_marker_file)

  all_seurat_celltype <- save_final_cell_annotation_outputs(all_seurat_4, annotation = annotation_stat,
      save_final_rds = TRUE)
}
