plot_marker_pairing_counts <- function(result, marker_cdr3) {
  summary <- result$summary[1, , drop = FALSE]
  overview <- data.frame(metric = c("Distinct γ–δ pairs", "Cells carrying marker δ", "Cells with single γ–δ pair"),
    count = c(summary$distinct_CDR3g_d_pairs, summary$cells_with_CDR3d, summary$single_pair_cells))
  overview$metric <- factor(overview$metric, levels = rev(overview$metric))
  stats_plot <- ggplot2::ggplot(overview, ggplot2::aes(count, metric)) +
    ggplot2::geom_col(fill = "#D62728", width = .65) +
    ggplot2::geom_text(ggplot2::aes(label = count), hjust = -.15, size = 4.3) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(.01, .35)), breaks = scales::breaks_pretty(n = 3)) +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::labs(title = "Marker summary", x = "Count", y = NULL)
  pairs <- result$pairs
  if (nrow(pairs)) {
    pairs$CDR3g <- factor(pairs$CDR3g, levels = rev(as.character(pairs$CDR3g)))
    pairs$label <- sprintf("%d (%.1f%%)", pairs$cells_with_pair, pairs$percent_of_marker_cells)
    partner_plot <- ggplot2::ggplot(pairs, ggplot2::aes(cells_with_pair, CDR3g)) +
      ggplot2::geom_col(fill = "#756BB1", width = .7) +
      ggplot2::geom_text(ggplot2::aes(label = label), hjust = -.1, size = 4.3) +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(.01, .5)), breaks = scales::breaks_pretty(n = 4)) +
      ggplot2::theme_classic(base_size = 12) +
      ggplot2::labs(title = "CDR3γ partners of the marker CDR3δ", x = "Cells with the γ–δ pair", y = "CDR3γ sequence")
  } else {
    partner_plot <- plot_empty("No unambiguous γ–δ pairs recovered")
  }
  patchwork::wrap_plots(stats_plot, partner_plot, ncol = 2, widths = c(1, 1.5)) +
    patchwork::plot_annotation(title = "Marker CDR3δ pairing and cell counts", subtitle = marker_cdr3,
      caption = paste0("Final annotated cells pooled across samples. Pairs require one productive TRD and one productive TRG sequence per cell.\n",
        "Partner labels: cell count (% of all marker-positive cells). Multi-chain cells excluded from pairing: ",
        summary$ambiguous_pair_cells, "; marker cells without TRG: ", summary$no_gamma_cells, "."))
}
