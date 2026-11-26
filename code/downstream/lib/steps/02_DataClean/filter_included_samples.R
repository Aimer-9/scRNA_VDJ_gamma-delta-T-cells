# Restrict expression cells and contigs to the same selected sample set.
filter_included_samples <- function(seurat_obj, annotation, metadata) {
  included_sample_ids <- metadata$sample_id
  included_sample_names <- metadata$sample_name

  seurat_obj$group <- normalise_group_values(seurat_obj$group)
  seurat_obj$sample_name <- normalise_sample_name_values(seurat_obj$sample_name)
  annotation$group <- normalise_group_values(annotation$group)
  annotation$sample_name <- normalise_sample_name_values(annotation$sample_name)

  seurat_obj <- subset(
    seurat_obj,
    subset = orig.ident %in% included_sample_ids & sample_name %in% included_sample_names
  )
  seurat_obj$group <- factor(seurat_obj$group, levels = group_levels)
  seurat_obj$sample_name <- factor(seurat_obj$sample_name, levels = sample_name_levels)

  annotation <- annotation %>%
    filter(sample %in% included_sample_ids & sample_name %in% included_sample_names)
  annotation$group <- factor(annotation$group, levels = group_levels)
  annotation$sample_name <- factor(annotation$sample_name, levels = sample_name_levels)

  list(seurat = seurat_obj, annotation = annotation)
}
