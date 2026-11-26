make_pseudotime_heatmap <- function(pt_matrix) {
  Heatmap(
    pt_matrix,
    name = "z-score",
    col = colorRamp2(c(-2, 0, 2), c("#053061", "#F7F7F7", "#67001F")),
    show_row_names = FALSE,
    show_column_names = FALSE,
    row_names_gp = gpar(fontsize = 12, fontfamily = publication_font_family()),
    km = 5,
    row_title_rot = 0,
    cluster_rows = TRUE,
    cluster_row_slices = FALSE,
    cluster_columns = FALSE
  )
}
