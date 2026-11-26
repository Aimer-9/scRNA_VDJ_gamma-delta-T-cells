make_heatmap_colors <- function(matrix) {
  colorRamp2(
    c(0, max(1, max(matrix, na.rm = TRUE))),
    hcl_palette = "Blues 3",
    reverse = TRUE
  )
}
