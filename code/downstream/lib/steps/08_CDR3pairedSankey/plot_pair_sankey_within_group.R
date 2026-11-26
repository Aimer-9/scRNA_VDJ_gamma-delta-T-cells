plot_pair_sankey_within_group <- function(top_pairs) {
  trd_factor <- get_pair_factor_levels(top_pairs, "TRD")
  trg_factor <- get_pair_factor_levels(top_pairs, "TRG")
  sample_counts <- summarise_pair_sample_counts(top_pairs, c("TRD", "TRG", "group"))

  top_pairs %>%
    merge(sample_counts, by = c("TRD", "TRG", "group")) %>%
    ggplot(aes(
      y = percent,
      axis1 = factor(TRD, levels = trd_factor),
      axis2 = sample_name,
      axis3 = factor(TRG, levels = trg_factor)
    )) +
    geom_stratum(width = 1 / 6) +
    geom_alluvium(aes(
      fill = sample_name,
      alpha = ifelse(sample_n > 1, 0.5, 0)
    ), width = 1 / 12) +
    geom_text(
      stat = "stratum",
      aes(label = after_stat(ifelse(
        stratum %in% as.character(top_pairs$sample_name),
        as.character(stratum),
        ""
      ))),
      size = 2.8
    ) +
    theme_test() +
    scale_x_continuous(
      breaks = 1:3,
      labels = c("TRD", "Sample Name", "TRG")
    ) +
    scale_fill_manual(values = color_sample_name) +
    facet_wrap(~group, ncol = 1, scales = "free_y") +
    theme(
      legend.position = "none",
      strip.background = element_blank(),
      axis.title.y = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank()
    )
}
