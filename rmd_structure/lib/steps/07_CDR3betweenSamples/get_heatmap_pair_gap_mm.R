get_heatmap_pair_gap_mm <- function(matrix, cell_size_mm, gap_cells = shared_heatmap_gap_cells) {
    gap_cells <- min(gap_cells, ncol(matrix))
    -(ncol(matrix) - gap_cells) * cell_size_mm
}
