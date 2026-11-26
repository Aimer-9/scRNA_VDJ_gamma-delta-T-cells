make_sox4_heatmap <- function(expression_matrix, groups, association_table) {
  if (nrow(expression_matrix) == 0L) {
    return(NULL)
  }
  group_levels <- unique(groups[colnames(expression_matrix)])
  mean_expression <- vapply(
    group_levels,
    function(group_name) {
      cells <- names(groups)[groups == group_name]
      cells <- intersect(cells, colnames(expression_matrix))
      Matrix::rowMeans(expression_matrix[, cells, drop = FALSE])
    },
    numeric(nrow(expression_matrix))
  )
  rownames(mean_expression) <- rownames(expression_matrix)
  colnames(mean_expression) <- group_levels

  row_sd <- apply(mean_expression, 1, sd)
  row_sd[is.na(row_sd) | row_sd == 0] <- 1
  z_matrix <- sweep(mean_expression, 1, rowMeans(mean_expression), "-")
  z_matrix <- sweep(z_matrix, 1, row_sd, "/")

  direction_by_target <- association_table %>%
    filter(target %in% rownames(z_matrix)) %>%
    group_by(target) %>%
    slice_max(order_by = abs(spearman_rho), n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    select(target, direction)
  row_direction <- direction_by_target$direction[match(rownames(z_matrix), direction_by_target$target)]
  row_direction[is.na(row_direction)] <- "not_estimated"

  row_ha <- rowAnnotation(
    association = row_direction,
    col = list(
      association = c(
        promotion_association = "#B2182B",
        inhibition_association = "#2166AC",
        neutral = "#BDBDBD",
        not_estimated = "#F0F0F0"
      )
    ),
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
    row_title = "SOX4 target genes",
    column_title = "Mean target expression by T-cell state"
  )
}
