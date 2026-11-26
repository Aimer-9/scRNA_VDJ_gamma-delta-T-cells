plot_pair_sankey_among_groups <- function(top_pairs) {
  trd_factor <- get_pair_factor_levels(top_pairs, "TRD")
  trg_factor <- get_pair_factor_levels(top_pairs, "TRG")
  sample_counts <- summarise_pair_sample_counts(top_pairs, c("TRD", "TRG"))

  top_pairs %>%
    merge(sample_counts, by = c("TRD", "TRG")) %>%
    ggplot(aes(
      y = n,
      axis1 = factor(TRD, levels = trd_factor),
      axis2 = sample_name,
      axis3 = factor(TRG, levels = trg_factor)
    )) +
    geom_stratum(width = 1 / 6) +
    geom_alluvium(aes(
      fill = group,
      alpha = ifelse(sample_n > 1, 0.5, 0)
    ), width = 1 / 12) +
    geom_text(
      stat = "stratum",
      aes(label = after_stat(ifelse(
        stratum %in% as.character(top_pairs$sample_name),
        as.character(stratum),
        ""
      ))),
      size = 3
    ) +
    theme_test() +
    scale_x_continuous(
      breaks = 1:3,
      labels = c("TRD", "Sample Name", "TRG")
    ) +
    scale_fill_manual(values = color_group) +
    theme(
      legend.position = "none",
      axis.title.y = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank()
    )
}
