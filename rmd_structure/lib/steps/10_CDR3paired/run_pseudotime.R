run_pseudotime <- function(seurat_obj) {
    set.seed(downstream_seed)
    cds <- prepare_monocle_object(seurat_obj)
    cds <- cluster_cells(cds, reduction_method = "UMAP", random_seed = downstream_seed)
    cds <- learn_graph(cds, use_partition = TRUE)
    root_node <- get_earliest_principal_node(cds, trajectory_root_cell_type)
    order_cells(cds, root_pr_nodes = root_node)
}
