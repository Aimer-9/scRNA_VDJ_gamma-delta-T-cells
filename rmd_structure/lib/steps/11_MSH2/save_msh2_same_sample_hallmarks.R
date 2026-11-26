save_msh2_same_sample_hallmarks <- function(scores, membership, control_label, sample_name,
    pathways, overwrite = FALSE) {
  positive <- membership$cell_id[membership$marker]
  negative <- membership$cell_id[membership$nonmarker]
  if (!length(positive) || !length(negative)) return(invisible(NULL))
  selected <- c(positive, negative)
  if (!all(selected %in% colnames(scores))) stop("Missing same-sample cells in Hallmark scores")
  groups <- factor(c(rep("Marker", length(positive)), rep(control_label, length(negative))),
    levels = c("Marker", control_label))
  names(groups) <- selected
  for (selected_only in c(FALSE, TRUE)) {
    plot <- make_hallmark_heatmap(scores[, selected, drop = FALSE], groups,
      pathways = if (selected_only) pathways else NULL, column_angle = 60, square_cells = TRUE)
    name <- paste0("msh2_marker_same_sample_hallmark_heatmap", if (selected_only) "_selected" else "")
    n <- if (selected_only) length(intersect(pathways, rownames(scores))) else nrow(scores)
    save_plot(plot + ggplot2::labs(title = paste(sample_name, "marker versus non-marker Hallmark activity")),
      name, 10, max(8, n * .25 + 4), overwrite = overwrite, fit = FALSE)
  }
  invisible(NULL)
}
