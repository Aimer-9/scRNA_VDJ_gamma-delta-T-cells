make_toprank_cell_metadata <- function(seurat_obj, top_pairs) {
  # Cache selected cells as metadata only. The downstream trajectory subset is
  # rebuilt from all_seurat_celltype.rds on each run, which avoids writing a
  # second large Seurat object for a selection that is just a cell list.
  selected_pair_ids <- paste(top_pairs$TRD, top_pairs$TRG, sep = "||")
  seurat_obj@meta.data %>%
    rownames_to_column("cell_id") %>%
    mutate(pair_id = paste(TRD, TRG, sep = "||")) %>%
    filter(
      !group %in% excluded_shared_pair_groups,
      str_detect(as.character(cell_type), "Vd2"),
      pair_id %in% selected_pair_ids
    )
}
