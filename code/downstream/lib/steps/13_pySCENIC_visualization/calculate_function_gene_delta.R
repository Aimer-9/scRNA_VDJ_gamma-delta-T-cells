calculate_function_gene_delta <- function(expression_summary, ident_1 = "ZOL FOXP3+ Vd2") {
  if (nrow(expression_summary) == 0L) {
    return(tibble())
  }
  references <- setdiff(unique(expression_summary$group), ident_1)
  bind_rows(lapply(references, function(ident_2) {
    ident_1_data <- expression_summary %>%
      filter(group == ident_1) %>%
      select(gene, function_group, mean_ident_1 = mean_expression, pct_ident_1 = percent_expressing, n_ident_1 = n_cells)
    ident_2_data <- expression_summary %>%
      filter(group == ident_2) %>%
      select(gene, mean_ident_2 = mean_expression, pct_ident_2 = percent_expressing, n_ident_2 = n_cells)
    ident_1_data %>%
      inner_join(ident_2_data, by = "gene") %>%
      mutate(
        comparison = paste0(make.names(ident_1), "_vs_", make.names(ident_2)),
        ident_1 = ident_1,
        ident_2 = ident_2,
        delta_mean_expression = mean_ident_1 - mean_ident_2,
        delta_percent_expressing = pct_ident_1 - pct_ident_2,
        abs_delta_mean_expression = abs(delta_mean_expression),
        higher_in = ifelse(delta_mean_expression >= 0, ident_1, ident_2),
        .before = 1
      )
  })) %>%
    arrange(comparison, desc(abs_delta_mean_expression), gene)
}
