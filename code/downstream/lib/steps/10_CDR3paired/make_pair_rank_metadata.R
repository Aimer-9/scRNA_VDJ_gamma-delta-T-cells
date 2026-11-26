make_pair_rank_metadata <- function(paired_ranked) {
  # Convert the full paired CDR3 table into a small barcode-level metadata
  # table. This is the only state needed to reattach pair rank labels to a
  # Seurat object; saving it avoids repeated writes of full Seurat objects.
  paired_ranked %>%
    transmute(
      barcode,
      TRD,
      TRG,
      rank,
      TRDG_pair_n = n,
      rank_top10 = ifelse(
        is.na(rank),
        "other_pair",
        ifelse(rank <= top_rank_n, paste0("rank_", rank, "_pair"), "other_pair")
      )
    ) %>%
    distinct(barcode, .keep_all = TRUE) %>%
    mutate(
      rank_top10 = factor(
        rank_top10,
        levels = c(paste0("rank_", seq_len(top_rank_n), "_pair"), "other_pair")
      )
    )
}
