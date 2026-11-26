plot_top10_pair_proportion <- function(seurat_obj) {
  # Show how much of each condition group is occupied by the globally top
  # paired TRD+TRG clones. AB3 is excluded here because it is not part of the
  # intended shared-clone comparison for this plot.
  seurat_obj@meta.data %>%
    group_by(rank_top10, group) %>%
    tally() %>%
    group_by(group) %>%
    mutate(rank_percent = n / sum(n)) %>%
    filter(rank_top10 != "other_pair", !group %in% excluded_shared_pair_groups) %>%
    mutate(rank_top10 = factor(
      rank_top10,
      levels = paste0("rank_", seq_len(top_rank_n), "_pair")
    )) %>%
    ggplot(aes(x = group, y = rank_percent * 100, fill = rank_top10)) +
    geom_col(color = "white", width = 0.8) +
    coord_flip() +
    scale_fill_manual(values = colors_rank_pair) +
    theme_test() +
    ylab("Percentage of Cells (%)") +
    xlab("") +
    labs(fill = "Top 10 TRDG clone")
}
