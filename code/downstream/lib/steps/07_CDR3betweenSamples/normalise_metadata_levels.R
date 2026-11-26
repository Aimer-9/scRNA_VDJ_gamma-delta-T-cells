normalise_metadata_levels <- function(seurat_obj, annotation) {
  seurat_obj$group <- factor(normalise_group_values(seurat_obj$group), levels = group_levels)
  seurat_obj$sample_name <- factor(normalise_sample_name_values(seurat_obj$sample_name), levels = sample_name_levels)
  seurat_obj$cell_type <- factor(normalise_cell_type_values(seurat_obj$cell_type), levels = cell_type_levels)

  annotation <- annotation %>%
    mutate(
      group = factor(normalise_group_values(group), levels = group_levels),
      sample_name = factor(normalise_sample_name_values(sample_name), levels = sample_name_levels),
      cell_type = factor(normalise_cell_type_values(cell_type), levels = cell_type_levels)
    )

  list(seurat = seurat_obj, annotation = annotation)
}
