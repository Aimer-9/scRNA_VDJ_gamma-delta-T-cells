plot_baseline_paired_overlap <- function(data, cultures = c("Blank", "AB3", "ZOL", "PAN", "MSH2"),
    colors = c(Baseline = "#0072B2", Culture = "#E69F00"), free_x = FALSE) {
  data$culture <- factor(data$culture, levels = cultures)
  data$denominator <- factor(data$denominator, levels = c("Baseline", "Culture"))
  data$lineage <- factor(data$lineage, levels = c("Vd1", "Vd2"))
  data$plot_value <- ifelse(is.finite(data$percentage), data$percentage, 0)
  data$label <- ifelse(is.finite(data$percentage),
    sprintf("%.1f%%\n(%d/%d)", data$percentage, data$shared_clonotypes, data$denominator_clonotypes), "NA\n(n = 0)")
  text_theme <- ggplot2::theme(text = ggplot2::element_text(size = 14),
    axis.text = ggplot2::element_text(size = 14), axis.title = ggplot2::element_text(size = 14),
    strip.text = ggplot2::element_text(size = 14), strip.background = ggplot2::element_blank(),
    legend.text = ggplot2::element_text(size = 13), legend.title = ggplot2::element_text(size = 13),
    plot.caption = ggplot2::element_text(size = 12), legend.position = "bottom")
  plot <- ggplot2::ggplot(data, ggplot2::aes(culture, plot_value, fill = denominator)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = .8), width = .7) +
    ggplot2::geom_text(ggplot2::aes(label = label), position = ggplot2::position_dodge(width = .8),
      vjust = -.25, size = 4.3) +
    ggplot2::facet_wrap(~lineage, ncol = if (length(cultures) > 3) 1 else 2,
      scales = if (free_x) "free_x" else "fixed",
      labeller = ggplot2::labeller(lineage = c(Vd1 = "Vδ1", Vd2 = "Vδ2"))) +
    ggplot2::scale_fill_manual(values = colors, drop = FALSE,
      labels = c(Baseline = paste0(unique(data$baseline), " repertoire"), Culture = "Culture repertoire")) +
    ggplot2::scale_y_continuous(limits = c(0,120), breaks = seq(0,100,25),
      labels = function(x) paste0(x, "%"), expand = ggplot2::expansion(mult = c(0,0))) +
    ggplot2::theme_bw(base_size = 14) + text_theme +
    ggplot2::labs(x = paste("Culture compared with", unique(data$baseline)), y = "Shared paired clonotypes (%)", fill = "Denominator",
      title = paste("Shared CDR3δ–CDR3γ pairs relative to", unique(data$baseline)),
      subtitle = "Two bars per culture: shared / Unexpanded pairs and shared / culture pairs",
      caption = "Labels: shared / total distinct pairs. Samples pooled within groups; observed, unrarefied overlap.\nVDJ-defined lineages; dual calls excluded. NA = no eligible pairs for that denominator.")
  attr(plot, "publication_theme_override") <- text_theme
  plot
}
