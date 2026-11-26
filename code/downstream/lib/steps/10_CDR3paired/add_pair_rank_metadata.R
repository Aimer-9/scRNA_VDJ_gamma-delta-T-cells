add_pair_rank_metadata <- function(seurat_obj, pair_rank_metadata) {
  # Remove older pair-rank columns before joining. Several users rerun this
  # script with cached RDS files, and stale metadata would otherwise produce
  # duplicated columns such as TRD.x/TRD.y or rank.x/rank.y. Old chain-only rank
  # columns are also removed because top-rank clone now means exact TRD+TRG pair.
  columns_to_remove <- intersect(
    c(
      "TRD", "TRG", "rank", "rank_top10", "TRDG_pair_n",
      "TRD_rank", "TRG_rank",
      "TRD_clone_n", "TRG_clone_n",
      "TRD_top10_clone", "TRG_top10_clone"
    ),
    colnames(seurat_obj@meta.data)
  )
  if (length(columns_to_remove) > 0) {
    seurat_obj@meta.data[, columns_to_remove] <- NULL
  }

  pair_metadata <- seurat_obj@meta.data %>%
    rownames_to_column("cell_id") %>%
    left_join(
      pair_rank_metadata %>% select(barcode, TRD, TRG, rank, TRDG_pair_n, rank_top10),
      by = "barcode"
    ) %>%
    column_to_rownames("cell_id")
  seurat_obj@meta.data <- pair_metadata
  seurat_obj$rank_top10 <- as.character(seurat_obj$rank_top10)
  seurat_obj$rank_top10[is.na(seurat_obj$rank_top10)] <- "other_pair"
  seurat_obj$rank_top10 <- factor(
    seurat_obj$rank_top10,
    levels = c(paste0("rank_", seq_len(top_rank_n), "_pair"), "other_pair")
  )
  seurat_obj
}
