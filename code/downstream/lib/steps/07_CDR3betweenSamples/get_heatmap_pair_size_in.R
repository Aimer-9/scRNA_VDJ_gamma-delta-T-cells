get_heatmap_pair_size_in <- function(matrix,
                                     cell_size_mm,
                                     gap_cells = shared_heatmap_gap_cells,
                                     width_margin_in = shared_heatmap_width_margin_in,
                                     height_margin_in = shared_heatmap_height_margin_in) {
  gap_cells <- min(gap_cells, ncol(matrix))
  effective_width_mm <- (ncol(matrix) + gap_cells) * cell_size_mm
  height_mm <- nrow(matrix) * cell_size_mm

  list(
    width = effective_width_mm / 25.4 + width_margin_in,
    height = height_mm / 25.4 + height_margin_in
  )
}
