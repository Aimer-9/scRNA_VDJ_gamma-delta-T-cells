run_graph_test <- function(cds) {
    sf_available <- requireNamespace("sf", quietly = TRUE) && tryCatch({
        suppressPackageStartupMessages(library(sf, quietly = TRUE, character.only = TRUE))
        TRUE
    }, error = function(e) {
        message("[SKIP] Monocle3 graph_test unavailable because sf cannot load: ", conditionMessage(e))
        FALSE
    })
    if (!sf_available) {
        return(NULL)
    }
    cores <- max(1, round(parallel::detectCores() * graph_test_core_fraction))
    cells_per_gene <- rowSums(exprs(cds) > 0)
    genes_to_test <- names(cells_per_gene[cells_per_gene > min_cells_per_gene_for_graph_test])
    subset_cds <- cds[genes_to_test, ]
    tryCatch(graph_test(subset_cds, neighbor_graph = "principal_graph", cores = cores), error = function(e) {
        message("[SKIP] Monocle3 graph_test failed: ", conditionMessage(e))
        NULL
    })
}
