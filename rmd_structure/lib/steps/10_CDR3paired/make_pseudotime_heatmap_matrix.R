make_pseudotime_heatmap_matrix <- function(cds, graph_test_result) {
    if (is.null(graph_test_result) || nrow(graph_test_result) == 0) {
        return(NULL)
    }
    sig_genes <- graph_test_result %>% filter(q_value == 0 & morans_test_statistic > 0.3) %>% arrange(desc(morans_test_statistic)) %>%
        rownames()
    if (length(sig_genes) == 0) {
        message("[SKIP] No significant graph_test genes for pseudotime heatmap.")
        return(NULL)
    }
    pt_matrix <- as.matrix(exprs(cds)[match(sig_genes, rownames(rowData(cds))), order(pseudotime(cds))])
    pt_matrix <- t(apply(pt_matrix, 1, function(x) smooth.spline(x, df = 3)$y))
    t(apply(pt_matrix, 1, function(x) (x - mean(x))/sd(x)))
}
