get_earliest_principal_node <- function(cds, cell_type) {
    cell_ids <- which(colData(cds)$cell_type == cell_type)
    if (length(cell_ids) == 0) {
        fallback_cell_type <- names(sort(table(colData(cds)$cell_type), decreasing = TRUE))[1]
        message("Root cell type '", cell_type, "' not found in Monocle3 subset; using '", fallback_cell_type,
            "' instead.")
        cell_ids <- which(colData(cds)$cell_type == fallback_cell_type)
    }
    closest_vertex <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
    closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
    igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names(which.max(table(closest_vertex[cell_ids,
        ]))))]
}
