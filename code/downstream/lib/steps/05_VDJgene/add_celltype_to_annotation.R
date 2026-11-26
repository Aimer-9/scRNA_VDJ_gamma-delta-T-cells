add_celltype_to_annotation <- function(annotation, seurat_obj) {
  annotation %>%
    filter(barcode %in% colnames(seurat_obj)) %>%
    merge(
      seurat_obj@meta.data[, c("barcode", "cell_type")],
      by = "barcode"
    ) %>%
    mutate(
      group = factor(normalise_group_values(group), levels = group_levels),
      sample_name = factor(normalise_sample_name_values(sample_name), levels = sample_name_levels),
      cell_type = factor(cell_type, levels = cell_type_levels)
    )
}
