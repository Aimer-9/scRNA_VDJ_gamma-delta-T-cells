set_publication_heatmap_options <- function() {
  if (!requireNamespace("ComplexHeatmap", quietly = TRUE)) return(invisible(NULL))
  size <- max(12, get0("publication_font_size", inherits = TRUE, ifnotfound = 12))
  title <- max(size, get0("publication_title_size", inherits = TRUE, ifnotfound = 14))
  family <- publication_font_family()
  ComplexHeatmap::ht_opt(
    heatmap_row_names_gp = grid::gpar(fontsize = size, fontfamily = family),
    heatmap_column_names_gp = grid::gpar(fontsize = size, fontfamily = family),
    heatmap_row_title_gp = grid::gpar(fontsize = title, fontfamily = family, fontface = "bold"),
    heatmap_column_title_gp = grid::gpar(fontsize = title, fontfamily = family, fontface = "bold"),
    legend_title_gp = grid::gpar(fontsize = size, fontfamily = family),
    legend_labels_gp = grid::gpar(fontsize = size, fontfamily = family))
  invisible(NULL)
}
