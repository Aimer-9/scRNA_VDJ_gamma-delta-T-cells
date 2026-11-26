plot_doublet_receptor_diagnostics <- function(audit, summaries) {
  long <- audit |>
    dplyr::select(sample_name, doublet_score, trd_category, trg_category) |>
    tidyr::pivot_longer(c(trd_category, trg_category), names_to = "chain", values_to = "chain_count") |>
    dplyr::mutate(chain = ifelse(chain == "trd_category", "TRD", "TRG"))
  distributions <- ggplot2::ggplot(long, ggplot2::aes(chain_count, doublet_score, fill = chain)) +
    ggplot2::geom_boxplot(outlier.shape = NA, width = 0.65) +
    ggplot2::facet_wrap(~sample_name + chain, ncol = 6, drop = TRUE) +
    ggplot2::scale_fill_manual(values = c(TRD = "#1f77b4", TRG = "#ff7f0e")) +
    ggplot2::labs(x = "Productive contigs per cell (3+ pooled)", y = "scDblFinder score", fill = "Chain") +
    ggplot2::theme_bw() + ggplot2::theme(legend.position = "bottom")
  grid <- ggplot2::ggplot(summaries$combinations,
    ggplot2::aes(trd_category, trg_category, fill = median_doublet_score)) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::geom_label(ggplot2::aes(label = sprintf("%.1f%%", percent_of_sample)),
      fill = "white", colour = "black", size = 4.23,
      label.padding = grid::unit(0.1, "lines"), linewidth = 0) +
    ggplot2::facet_wrap(~sample_name, ncol = 4) +
    ggplot2::scale_fill_viridis_c() + ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::scale_y_discrete(drop = FALSE) + ggplot2::coord_fixed() +
    ggplot2::labs(x = "TRD productive contigs per cell", y = "TRG productive contigs per cell",
      fill = "Median doublet score", subtitle = "Labels: % of all scored cells per sample; 3+ counts pooled",
      caption = "Includes cells with no productive TRD/TRG contigs. Unobserved combinations are blank.") +
    ggplot2::theme_bw() + ggplot2::theme(legend.position = "bottom")
  outcomes <- ggplot2::ggplot(summaries$outcomes,
    ggplot2::aes(sample_name, percent_of_sample, fill = doublet_class)) +
    ggplot2::geom_col() + ggplot2::facet_wrap(~receptor_filter_status, ncol = 3) +
    ggplot2::scale_fill_manual(values = c(singlet = "#4DAF4A", doublet = "#E41A1C")) +
    ggplot2::labs(x = NULL, y = "% of all cells scored in each sample", fill = "Predicted class") +
    ggplot2::theme_bw() + ggplot2::theme(legend.position = "bottom",
      axis.text.x = ggplot2::element_text(angle = 60, hjust = 1))
  list(distributions = distributions, grid = grid, outcomes = outcomes)
}
