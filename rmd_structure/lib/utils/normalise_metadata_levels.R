normalise_metadata_levels <- function(seurat_obj) {
    seurat_obj$group <- factor(normalise_group_values(seurat_obj$group), levels = group_levels)
    seurat_obj$sample_name <- factor(normalise_sample_name_values(seurat_obj$sample_name), levels = sample_name_levels)
    seurat_obj$cell_type <- factor(normalise_cell_type_values(seurat_obj$cell_type), levels = cell_type_levels)
    seurat_obj
}
