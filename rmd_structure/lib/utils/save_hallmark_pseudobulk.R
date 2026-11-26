save_hallmark_pseudobulk <- function(scores, seurat_obj, filename, population_cols = "cell_type",
                                    pathways = NULL, min_cells = 20L, extra_populations = list(),
                                    overwrite = FALSE) {
  if (!is.null(pathways)) scores <- scores[intersect(pathways, rownames(scores)), , drop = FALSE]
  if (!nrow(scores)) {
    message("[SKIP] No pathways for sample-level Hallmark companion: ", filename)
    return(invisible(NULL))
  }
  summary <- aggregate_hallmark_by_sample(scores, seurat_obj@meta.data, population_cols,
    min_cells = min_cells, extra_populations = extra_populations)
  stem <- paste0(filename, "_pseudobulk")
  export_matrix <- function(x, suffix) {
    frame <- data.frame(pathway = rownames(x), as.data.frame(x, check.names = FALSE), check.names = FALSE)
    write.csv(frame, file.path(table_dir, paste0(stem, suffix, ".csv")), row.names = FALSE)
  }
  write.csv(summary$columns, file.path(table_dir, paste0(stem, "_columns.csv")), row.names = FALSE)
  export_matrix(summary$means, "_mean_auc")
  export_matrix(summary$zscore, "_zscore")
  columns <- summary$columns[summary$columns$included, , drop = FALSE]
  if (!nrow(columns)) {
    plot <- ggplot2::ggplot() + ggplot2::theme_void() +
      ggplot2::labs(title = "No sample/population meets the Hallmark cell threshold",
        subtitle = paste("Minimum cells:", min_cells))
    save_plot(plot, stem, 10, 6, overwrite = overwrite, fit = FALSE)
    return(invisible(summary))
  }
  z <- summary$zscore
  long <- data.frame(pathway = rep(rownames(z), times = ncol(z)),
    column_id = rep(colnames(z), each = nrow(z)), zscore = as.vector(z))
  long$pathway <- factor(long$pathway, levels = rev(rownames(z)))
  long$column_id <- factor(long$column_id, levels = columns$column_id)
  labels <- paste0(columns$population, "\n", columns$sample_name, " (n=", columns$n_cells, ")")
  names(labels) <- columns$column_id
  # Rotated labels extend left of the first tile. Reserve margin as well as
  # bottom space, including when short pathway labels leave little y-axis room.
  label_chars <- max(nchar(columns$population), nchar(paste0(columns$sample_name, " (n=", columns$n_cells, ")")))
  left_margin_pt <- max(36, label_chars * 3.5)
  plot <- ggplot2::ggplot(long, ggplot2::aes(column_id, pathway, fill = zscore)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.2) + ggplot2::coord_fixed() +
    ggplot2::scale_x_discrete(labels = labels, drop = FALSE) +
    ggplot2::scale_y_discrete(labels = format_hallmark_pathway_labels, drop = FALSE) +
    ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, vjust = 1, size = 12),
      axis.text.y = ggplot2::element_text(size = 12), legend.position = "right",
      plot.title.position = "plot",
      plot.margin = ggplot2::margin(t = 10, r = 15, b = 15, l = left_margin_pt)) +
    ggplot2::labs(x = NULL, y = NULL, fill = "Row z-score",
      title = "Sample-level Hallmark activity",
      subtitle = paste0("Mean AUCell per sample x population; minimum ", min_cells,
        " cells; descriptive, no replicate-level significance"))
  # Keep one figure, square tiles, and 12 pt labels; expand with column count.
  save_plot(plot, stem, max(10, ncol(z) * 0.25 + 7) + left_margin_pt / 72, max(8, nrow(z) * 0.25 + 6),
    overwrite = overwrite, fit = FALSE)
  invisible(summary)
}
