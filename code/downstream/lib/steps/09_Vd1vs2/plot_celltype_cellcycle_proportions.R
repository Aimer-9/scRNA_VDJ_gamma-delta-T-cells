# Complementary views: phase distribution within cell type, or cell types within phase.
plot_celltype_cellcycle_proportions <- function(data, denominator = c("cell_type", "Phase")) {
  denominator <- match.arg(denominator)
  within_type <- denominator == "cell_type"
  category <- if (within_type) "cell_type" else "Phase"
  fill <- if (within_type) "Phase" else "cell_type"
  percent <- if (within_type) "percent_within_celltype" else "percent_within_phase"
  palette <- if (within_type) color_cellcycle else color_celltype
  categories <- levels(data[[category]])
  if (is.null(categories)) categories <- unique(as.character(data[[category]]))
  fills <- levels(data[[fill]])
  if (is.null(fills)) fills <- unique(as.character(data[[fill]]))
  palette <- c(palette, setNames(rep("#BDBDBD", length(setdiff(fills, names(palette)))), setdiff(fills, names(palette))))
  data <- data[is.finite(data[[percent]]), , drop = FALSE]
  data[[category]] <- factor(data[[category]], levels = categories)
  data[[fill]] <- factor(data[[fill]], levels = fills)
  data$label <- ifelse(data[[percent]] >= 8, sprintf("%.1f%%", data[[percent]]), "")
  ggplot2::ggplot(data, ggplot2::aes(x = .data[[percent]], y = .data[[category]], fill = .data[[fill]])) +
    ggplot2::geom_col(width = .75, position = ggplot2::position_stack(reverse = TRUE)) +
    ggplot2::geom_text(ggplot2::aes(label = label), position = ggplot2::position_stack(vjust = .5, reverse = TRUE),
      size = 4.3, show.legend = FALSE) +
    ggplot2::scale_y_discrete(limits = function(x) rev(x)) +
    ggplot2::scale_x_continuous(breaks = c(0, 25, 50, 75, 100), limits = c(0, 100),
      expand = ggplot2::expansion(mult = c(0, .01))) +
    ggplot2::scale_fill_manual(values = palette, breaks = fills) +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(legend.position = "bottom", axis.title.y = ggplot2::element_blank()) +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = if (within_type) 1 else 3, byrow = TRUE)) +
    ggplot2::labs(x = "Cells (%)", fill = if (within_type) "Cell-cycle phase" else "Cell type",
      title = if (within_type) "Cell-cycle phases within each cell type" else "Cell types within each cell-cycle phase",
      caption = "Final annotated cells pooled across samples.\nComplete counts and percentages are provided in the CSV.")
}
