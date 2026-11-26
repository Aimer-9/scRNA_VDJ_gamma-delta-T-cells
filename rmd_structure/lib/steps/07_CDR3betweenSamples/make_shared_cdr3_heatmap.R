make_shared_cdr3_heatmap <- function(matrix,
                                     chain_label,
                                     triangle,
                                     cell_size_mm,
                                     cell_number_font_size,
                                     row_name_font_size,
                                     title_font_size,
                                     group_label = "sample", top_n = 100L) {
  ComplexHeatmap::Heatmap(
    matrix,
    rect_gp = gpar(type = "none"),
    width = ncol(matrix) * unit(cell_size_mm, "mm"),
    height = nrow(matrix) * unit(cell_size_mm, "mm"),
    show_row_names = triangle == "lower",
    show_column_names = FALSE,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    row_names_side = "left",
    row_names_gp = gpar(fontsize = max(12, row_name_font_size), fontfamily = publication_font_family()),
    show_heatmap_legend = FALSE,
    column_title = sprintf("Shared %s sequences (top %d per %s)", chain_label, top_n, group_label),
    column_title_side = ifelse(triangle == "lower", "bottom", "top"),
    column_title_gp = gpar(fontsize = max(12, title_font_size), fontfamily = publication_font_family()),
    cell_fun = function(j, i, x, y, w, h, fill) {
      should_draw <- if (triangle == "lower") i >= j else i <= j
      if (should_draw) {
        grid.rect(x, y, w, h, gp = gpar(fill = fill, col = fill))
        grid.text(sprintf("%d", matrix[i, j]),
          x,
          y,
          gp = gpar(fontsize = max(12, cell_number_font_size), fontfamily = publication_font_family())
        )
      }
    },
    col = make_heatmap_colors(matrix)
  )
}
