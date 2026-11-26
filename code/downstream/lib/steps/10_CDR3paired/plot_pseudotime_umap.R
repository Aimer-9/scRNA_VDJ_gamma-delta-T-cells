plot_pseudotime_umap <- function(cds) {
  umap <- reducedDims(cds)$UMAP
  if (is.null(umap)) {
    stop("Missing UMAP reducedDims(cds)$UMAP for pseudotime plotting.", call. = FALSE)
  }
  plot_data <- tibble(
    cell_id = colnames(cds),
    UMAP_1 = umap[, 1],
    UMAP_2 = umap[, 2],
    pseudotime = pseudotime(cds)
  ) %>%
    filter(is.finite(pseudotime))

  umap_plot <- ggplot(plot_data, aes(x = UMAP_1, y = UMAP_2, color = pseudotime)) +
    geom_point(size = 0.8, alpha = 0.85) +
    scale_color_viridis_c(option = "plasma", name = "Pseudotime") +
    NoAxes()
  add_fixed_umap_coordinates(umap_plot)
}
