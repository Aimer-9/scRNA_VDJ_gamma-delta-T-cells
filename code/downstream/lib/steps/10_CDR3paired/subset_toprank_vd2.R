subset_toprank_vd2 <- function(seurat_obj, top_pairs) {
  # Subset by exact paired sequence ID. This avoids accidentally selecting cells
  # that share only TRD or only TRG with a selected pair.
  selected_pair_ids <- paste(top_pairs$TRD, top_pairs$TRG, sep = "||")
  cell_metadata <- seurat_obj@meta.data %>%
    rownames_to_column("cell_id") %>%
    mutate(pair_id = paste(TRD, TRG, sep = "||"))
  selected_cells <- cell_metadata %>%
    filter(
      !group %in% excluded_shared_pair_groups,
      str_detect(as.character(cell_type), "Vd2"),
      pair_id %in% selected_pair_ids
    ) %>%
    pull(cell_id)
  subset(seurat_obj, cells = selected_cells)
}
