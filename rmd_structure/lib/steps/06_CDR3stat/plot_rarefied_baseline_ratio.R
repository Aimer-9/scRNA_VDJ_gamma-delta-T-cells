plot_rarefied_baseline_ratio <- function(data, suffix = "", font_size = 14,
    facet_spacing_mm = 1.5, group_order = group_levels) {
  selected <- data[as.character(data$group) != "Unexpanded" & data$ratio_status == "OK", , drop = FALSE]
  selected$median <- selected$ratio_to_unexpanded
  plot <- plot_rarefied_boxplot(list(standardized = selected), suffix = suffix,
    font_size = font_size, facet_spacing_mm = facet_spacing_mm,
    group_order = group_order[group_order != "Unexpanded"])
  if (nrow(selected)) plot <- plot +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed", color = "red", linewidth = .5)
  plot + ggplot2::labs(
    title = paste0("TCR diversity relative to Unexpanded baseline", suffix),
    y = "Ratio to mean Unexpanded index",
    subtitle = "Each culture sample's sampling median / mean of Unexpanded sample medians",
    caption = "Dashed line = 1. Descriptive cross-sample ratios; missing or zero baselines are omitted and recorded in the CSV.")
}
