plot_shared_vd1_cdr3 <- function(result, max_sequences = 30L, sample_order = sample_name_levels) {
  data <- result$counts
  if (!nrow(data)) return(ggplot2::ggplot() + ggplot2::theme_void(base_size = 14) +
    ggplot2::labs(title = "No shared productive TRDV1 CDR3δ sequences detected"))
  rank <- aggregate(percent_vd1_cells ~ cdr3, data, max, na.rm = TRUE)
  rank <- rank[order(-rank$percent_vd1_cells, rank$cdr3), ]
  if (!is.null(max_sequences)) rank <- head(rank, max_sequences)
  data <- data[data$cdr3 %in% rank$cdr3, , drop = FALSE]
  samples <- unique(data[c("sample_name", "group")])
  samples <- samples[order(match(samples$group, c("Unexpanded", "AB3")),
    match(samples$sample_name, sample_order), samples$sample_name), ]
  data$sample_name <- factor(data$sample_name, levels = samples$sample_name)
  data$cdr3 <- factor(data$cdr3, levels = rev(rank$cdr3))
  text_theme <- ggplot2::theme(text = ggplot2::element_text(size = 14),
    axis.text = ggplot2::element_text(size = 13),
    axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, size = 13),
    strip.text = ggplot2::element_text(size = 14), strip.background = ggplot2::element_blank(),
    plot.caption = ggplot2::element_text(size = 12), legend.text = ggplot2::element_text(size = 12),
    legend.title = ggplot2::element_text(size = 13), legend.position = "bottom")
  plot <- ggplot2::ggplot(data, ggplot2::aes(sample_name, cdr3, fill = percent_vd1_cells)) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::geom_text(ggplot2::aes(label = contigs), size = 4.3) +
    ggplot2::scale_fill_gradient(low = "white", high = "#56B4E9", na.value = "grey90") +
    ggplot2::facet_grid(~group, scales = "free_x", space = "free_x") +
    ggplot2::theme_minimal(base_size = 14) + text_theme +
    ggplot2::labs(x = NULL, y = "Shared CDR3δ amino acid sequence", fill = "% of TRDV1 cells",
      title = "Shared Vδ1 CDR3δ sequences: Unexpanded and AB3",
      subtitle = "Numbers: contig counts; color: percentage of productive TRDV1 cells",
      caption = paste0("Showing ", nrow(rank), " of ", length(unique(result$counts$cdr3)),
        " shared sequences; all counts in CSV. Zero = not detected.\n", result$count_basis))
  attr(plot, "publication_theme_override") <- text_theme
  plot
}
