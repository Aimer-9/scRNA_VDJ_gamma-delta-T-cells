run_shared_cdr3_heatmaps <- function(annotation,
                                     group_column,
                                     group_levels,
                                     filename,
                                     cell_size_mm,
                                     width = NULL,
                                     height = NULL,
                                     ht_gap_mm = NULL,
                                     cell_number_font_size = 10,
                                     row_name_font_size = 10,
                                     title_font_size = 12) {
  group_label <- if (group_column == "sample_name") "sample" else if (group_column == "cell_type") "cell type" else group_column
  shared_table <- make_shared_cdr3_table(annotation, group_column, group_levels)
  trd_matrix <- make_shared_matrix(shared_table, "inter_trd")
  trg_matrix <- make_shared_matrix(shared_table, "inter_trg")

  trd_heatmap <- make_shared_cdr3_heatmap(
    trd_matrix,
    "CDR3δ",
    triangle = "lower",
    cell_size_mm = cell_size_mm,
    cell_number_font_size = cell_number_font_size,
    row_name_font_size = row_name_font_size,
    title_font_size = title_font_size,
    group_label = group_label, top_n = top_cdr3_n
  )
  trg_heatmap <- make_shared_cdr3_heatmap(
    trg_matrix,
    "CDR3γ",
    triangle = "upper",
    cell_size_mm = cell_size_mm,
    cell_number_font_size = cell_number_font_size,
    row_name_font_size = row_name_font_size,
    title_font_size = title_font_size,
    group_label = group_label, top_n = top_cdr3_n
  )

  if (is.null(ht_gap_mm)) {
    ht_gap_mm <- get_heatmap_pair_gap_mm(trd_matrix, cell_size_mm)
  }
  if (is.null(width) || is.null(height)) {
    plot_size <- get_heatmap_pair_size_in(trd_matrix, cell_size_mm)
    if (is.null(width)) {
      width <- plot_size$width
    }
    if (is.null(height)) {
      height <- plot_size$height
    }
  }

  save_heatmap_pair(
    trd_heatmap,
    trg_heatmap,
    filename,
    width,
    height,
    ht_gap_mm,
    overwrite = force_cdr3_between_samples_plot
  )

  list(
    shared_table = shared_table,
    trd_matrix = trd_matrix,
    trg_matrix = trg_matrix
  )
}
