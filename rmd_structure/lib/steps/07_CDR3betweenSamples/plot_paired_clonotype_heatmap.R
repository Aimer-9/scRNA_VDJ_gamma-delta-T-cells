plot_paired_clonotype_heatmap <- function(summary, set_order, max_clonotypes = 20L,
    min_shared_sets = 2L, title = "Paired CDR3δ–CDR3γ clonotypes") {
  data <- summary$counts
  occurrence <- table(data$clonotype)
  selected <- names(occurrence)[occurrence >= min_shared_sets]
  data <- data[data$clonotype %in% selected, , drop = FALSE]
  if (!nrow(data)) return(ggplot2::ggplot() + ggplot2::theme_void(base_size = 14) +
    ggplot2::labs(title = paste(title, "— no qualifying shared pairs")))
  ranking <- aggregate(percent_paired_cells ~ clonotype, data, max)
  ranking <- ranking[order(-ranking$percent_paired_cells, ranking$clonotype), ]
  if (!is.null(max_clonotypes)) ranking <- head(ranking, max_clonotypes)
  sets <- c(intersect(set_order, summary$totals$set), setdiff(summary$totals$set, set_order))
  plot_data <- expand.grid(clonotype = ranking$clonotype, set = sets, stringsAsFactors = FALSE)
  key <- function(x) paste(x$set, x$clonotype, sep = "::")
  index <- match(key(plot_data), key(data))
  plot_data$cells <- ifelse(is.na(index), 0L, data$cells[index])
  plot_data$paired_cells <- summary$totals$paired_cells[match(plot_data$set, summary$totals$set)]
  plot_data$percent <- ifelse(plot_data$paired_cells > 0, 100 * plot_data$cells / plot_data$paired_cells, NA_real_)
  plot_data$label <- ifelse(plot_data$paired_cells > 0, as.character(plot_data$cells), "NA")
  plot_data$set <- factor(plot_data$set, levels = sets)
  plot_data$clonotype <- factor(plot_data$clonotype, levels = rev(ranking$clonotype))
  labels <- unique(data[c("clonotype", "CDR3_delta", "CDR3_gamma")])
  row_labels <- setNames(paste0("δ: ", labels$CDR3_delta, "\nγ: ", labels$CDR3_gamma), labels$clonotype)
  text_theme <- ggplot2::theme(text = ggplot2::element_text(size = 14),
    axis.text = ggplot2::element_text(size = 12),
    axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, size = 12),
    legend.text = ggplot2::element_text(size = 12), legend.title = ggplot2::element_text(size = 13),
    plot.caption = ggplot2::element_text(size = 12), legend.position = "bottom")
  plot <- ggplot2::ggplot(plot_data, ggplot2::aes(set, clonotype, fill = percent)) +
    ggplot2::geom_tile(color = "white") + ggplot2::geom_text(ggplot2::aes(label = label), size = 4.3) +
    ggplot2::scale_fill_gradient(low = "white", high = "#56B4E9", na.value = "grey85") +
    ggplot2::scale_y_discrete(labels = row_labels) + ggplot2::theme_minimal(base_size = 14) + text_theme +
    ggplot2::labs(title = title, x = NULL, y = "Paired CDR3 amino acid sequences", fill = "% of paired cells",
      subtitle = "Numbers = cells; color = frequency among unambiguously paired cells",
      caption = paste0("Showing ", nrow(ranking), " of ", length(selected),
        " qualifying shared pairs. All observed pairs in CSV.\n0 = not detected; NA = no eligible paired cells. Group frequencies pool cells."))
  attr(plot, "publication_theme_override") <- text_theme
  plot
}
