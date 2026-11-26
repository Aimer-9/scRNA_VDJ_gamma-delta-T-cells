# Require both the raw sample ID and normalized sample name in current config.
filter_included_samples <- function(seurat_obj, metadata) {
    orig_ident <- get_metadata_vector(seurat_obj, "orig.ident")
    sample_names <- normalise_sample_name_values(get_metadata_vector(seurat_obj, "sample_name"))
    included_sample_ids <- coerce_column_vector(metadata, "sample_id")
    included_sample_names <- coerce_column_vector(metadata, "sample_name")
    keep_cells <- colnames(seurat_obj)[in_character_set(orig_ident, included_sample_ids) & in_character_set(sample_names,
        included_sample_names)]
    seurat_obj <- subset(seurat_obj, cells = keep_cells)
    seurat_obj@meta.data$group <- factor(normalise_group_values(get_metadata_vector(seurat_obj, "group")),
        levels = group_levels)
    seurat_obj@meta.data$sample_name <- factor(normalise_sample_name_values(get_metadata_vector(seurat_obj,
        "sample_name")), levels = sample_name_levels)
    seurat_obj
}
