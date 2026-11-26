make_function_gene_heatmap <- function(expression_summary, states = zol_foxp3_vd2_states) {
  if (nrow(expression_summary) == 0L) {
    return(NULL)
  }
  function_levels <- names(zol_foxp3_function_gene_sets)
  mean_matrix <- expression_summary %>%
    mutate(group = factor(group, levels = states)) %>%
    select(gene, function_group, group, mean_expression) %>%
    tidyr::pivot_wider(names_from = group, values_from = mean_expression, values_fill = 0) %>%
    arrange(function_group, gene)
  row_info <- mean_matrix %>% select(gene, function_group)
  matrix_data <- mean_matrix %>%
    select(-gene, -function_group) %>%
    as.matrix()
  rownames(matrix_data) <- row_info$gene
  matrix_data <- matrix_data[, intersect(states, colnames(matrix_data)), drop = FALSE]
  row_sd <- apply(matrix_data, 1, sd)
  row_sd[is.na(row_sd) | row_sd == 0] <- 1
  z_matrix <- sweep(matrix_data, 1, rowMeans(matrix_data), "-")
  z_matrix <- sweep(z_matrix, 1, row_sd, "/")
  row_function <- factor(row_info$function_group, levels = function_levels)
  names(row_function) <- row_info$gene
  module_colors <- setNames(
    c("#B2182B", "#E69F00", "#2166AC", "#4D9221")[seq_along(function_levels)],
    function_levels
  )
  row_ha <- rowAnnotation(
    module = row_function,
    col = list(module = module_colors),
    show_annotation_name = TRUE,
    annotation_name_gp = gpar(fontsize = 12, fontfamily = publication_font_family())
  )
  Heatmap(
    z_matrix,
    name = "expr z-score",
    col = colorRamp2(c(-2, 0, 2), c("#2166AC", "#F7F7F7", "#B2182B")),
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_row_names = TRUE,
    row_names_gp = gpar(fontsize = 12, fontfamily = publication_font_family()),
    column_names_gp = gpar(fontsize = 12, fontfamily = publication_font_family()),
    left_annotation = row_ha,
    width = grid::unit(ncol(z_matrix) * 6, "mm"),
    height = grid::unit(nrow(z_matrix) * 6, "mm"),
    row_title = "FOXP3-related genes",
    column_title = "Mean FOXP3-related gene expression by Vd2 state"
  )
}
