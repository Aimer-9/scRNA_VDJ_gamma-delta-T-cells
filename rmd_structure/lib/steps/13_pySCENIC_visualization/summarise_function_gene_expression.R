summarise_function_gene_expression <- function(expression_matrix, groups, gene_function_map) {
    present_genes <- intersect(gene_function_map$gene, rownames(expression_matrix))
    if (length(present_genes) == 0L) {
        return(tibble())
    }
    bind_rows(lapply(present_genes, function(gene) {
        expression <- dense_feature_vector(expression_matrix, gene)
        bind_rows(lapply(unique(groups), function(group_name) {
            cells <- names(groups)[groups == group_name]
            values <- expression[cells]
            tibble(gene = gene, group = group_name, n_cells = length(values), mean_expression = mean(values,
                na.rm = TRUE), median_expression = median(values, na.rm = TRUE), percent_expressing = mean(values >
                0, na.rm = TRUE) * 100)
        }))
    })) %>% left_join(gene_function_map, by = "gene") %>% relocate(function_group, .after = gene)
}
