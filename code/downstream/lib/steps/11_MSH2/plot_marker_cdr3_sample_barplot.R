plot_marker_cdr3_sample_barplot <- function(data, marker_sample, reference_sample) {
  samples <- unique(as.character(data$sample_name))
  samples <- c(intersect(sample_name_levels, samples), setdiff(samples, sample_name_levels))
  data$sample_name <- factor(data$sample_name, levels = rev(samples))
  data$group <- factor(data$group, levels = group_levels)
  data$panel <- factor(data$panel, levels = unique(data$panel))
  data$label <- ifelse(is.finite(data$target_cells) & data$productive_chain_cells > 0,
    sprintf("%s / %s (%.2f%%)", format(data$target_cells, big.mark = ",", trim = TRUE),
      format(data$productive_chain_cells, big.mark = ",", trim = TRUE), data$percent), data$detection_status)
  data$label_x <- ifelse(is.finite(data$target_cells), data$target_cells, 0)
  pair <- c(marker_sample, reference_sample)
  pair_text <- if (all(pair %in% samples)) paste0("* ", marker_sample, " and ", reference_sample, ": same PBMC collection.") else ""
  ggplot2::ggplot(data, ggplot2::aes(target_cells, sample_name, fill = group)) +
    ggplot2::geom_col(width = .7, na.rm = TRUE) +
    ggplot2::geom_text(ggplot2::aes(x = label_x, label = label), hjust = -.05, size = 4.3) +
    ggplot2::facet_wrap(~panel, ncol = 2, scales = "free_x") +
    ggplot2::scale_y_discrete(labels = function(x) ifelse(x %in% pair, paste0(x, " *"), x)) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(.01, .8)),
      breaks = scales::breaks_pretty(n = 4)) +
    ggplot2::scale_fill_manual(values = color_group, drop = TRUE) +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(legend.position = "bottom", axis.title.y = ggplot2::element_blank(),
      strip.background = ggplot2::element_blank()) +
    ggplot2::labs(x = "Cells carrying the CDR3 sequence", fill = "Group",
      title = "Marker CDR3δ and its dominant CDR3γ partner across matched samples",
      caption = paste("Labels: sequence-positive cells / cells with the respective productive chain (%); final annotated cells.",
        "The gamma panel counts the selected gamma regardless of its delta partner. Zero = not detected at the observed depth.",
        pair_text, sep = "\n"))
}
