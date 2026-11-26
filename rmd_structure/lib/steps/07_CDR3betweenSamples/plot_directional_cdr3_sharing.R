plot_directional_cdr3_sharing <- function(data, sample_order = sample_name_levels) {
  if (!nrow(data)) return(ggplot2::ggplot() + ggplot2::theme_void(base_size = 14) +
    ggplot2::labs(title = "No samples available for directional CDR3 sharing"))
  samples <- c(intersect(sample_order, unique(data$sample_a)), setdiff(unique(data$sample_a), sample_order))
  # Retain complementary matrix halves, including their self-comparison diagonals.
  row_index <- match(data$sample_a, samples)
  col_index <- match(data$sample_b, samples)
  visible <- (data$chain == "TRD" & row_index >= col_index) |
    (data$chain == "TRG" & row_index <= col_index)
  data <- data[visible, , drop = FALSE]
  data$x <- match(data$sample_b, samples)
  data$y <- length(samples) + 1 - match(data$sample_a, samples)
  pieces <- lapply(seq_len(nrow(data)), function(i) {
    cell <- data[i, ]
    rbind(data.frame(id = paste0(i, "a"), chain = cell$chain, denominator = "Row sample A",
      x = cell$x + c(-.5, -.5, .5), y = cell$y + c(-.5, .5, .5), value = cell$percent_a),
      data.frame(id = paste0(i, "b"), chain = cell$chain, denominator = "Column sample B",
      x = cell$x + c(-.5, .5, .5), y = cell$y + c(-.5, -.5, .5), value = cell$percent_b))
  })
  pieces <- do.call(rbind, pieces)
  format_percent <- function(x) ifelse(is.finite(x), paste0(format(round(x, 1), trim = TRUE), "%"), "NA")
  labels <- rbind(data.frame(chain = data$chain, x = data$x - .21, y = data$y + .21,
      label = format_percent(data$percent_a)),
    data.frame(chain = data$chain, x = data$x + .21, y = data$y - .21,
      label = format_percent(data$percent_b)))
  text_theme <- ggplot2::theme(text = ggplot2::element_text(size = 14),
    axis.text = ggplot2::element_text(size = 12),
    axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, size = 12),
    axis.title = ggplot2::element_text(size = 14), strip.text = ggplot2::element_text(size = 14),
    strip.background = ggplot2::element_blank(), legend.position = "bottom",
    legend.text = ggplot2::element_text(size = 12), legend.title = ggplot2::element_text(size = 13),
    plot.caption = ggplot2::element_text(size = 12), panel.grid = ggplot2::element_blank())
  plot <- ggplot2::ggplot(pieces, ggplot2::aes(x, y, group = id, fill = value)) +
    ggplot2::geom_polygon(color = "grey80", linewidth = .2) +
    ggplot2::geom_text(data = labels, ggplot2::aes(x, y, label = label),
      inherit.aes = FALSE, size = 4.3) +
    ggplot2::scale_fill_gradient(low = "white", high = "#56B4E9", limits = c(0, 100), na.value = "grey85") +
    ggplot2::scale_x_continuous(breaks = seq_along(samples), labels = samples, expand = c(0, 0)) +
    ggplot2::scale_y_continuous(breaks = seq_along(samples), labels = rev(samples), expand = c(0, 0)) +
    ggplot2::facet_wrap(~chain, nrow = 1,
      labeller = ggplot2::labeller(chain = c(TRD = "CDR3δ", TRG = "CDR3γ"))) +
    ggplot2::coord_fixed() + ggplot2::theme_bw(base_size = 14) + text_theme +
    ggplot2::labs(title = "Directional percentages of shared CDR3 sequences",
      x = "Column sample B", y = "Row sample A", fill = "Shared distinct CDR3s (%)",
      subtitle = "TRD: lower matrix half; TRG: upper matrix half. Each square: upper-left shared/A; lower-right shared/B",
      caption = paste0("Denominators: actual numbers of selected distinct CDR3s (up to top ", unique(data$top_n)[1],
        " per sample and chain).\nThese are sequence-set overlap percentages, not cell frequencies or Jaccard similarity. NA = empty denominator."))
  attr(plot, "publication_theme_override") <- text_theme
  plot
}
