get_gene_function_map <- function(gene_sets) {
    bind_rows(lapply(names(gene_sets), function(function_group) {
        tibble(gene = gene_sets[[function_group]], function_group = function_group)
    })) %>% distinct(gene, .keep_all = TRUE)
}
