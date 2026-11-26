make_zol_foxp3_function_gene_analysis <- function(
  auc_matrix,
  seurat_obj,
  assay,
  layer,
  states = zol_foxp3_vd2_states,
  gene_sets = zol_foxp3_function_gene_sets
) {
  if (!"cell_type" %in% colnames(seurat_obj@meta.data)) {
    message("[SKIP] Seurat metadata has no cell_type column for ZOL FOXP3+ function-gene analysis.")
    return(NULL)
  }
  cell_types <- as.character(seurat_obj@meta.data[colnames(auc_matrix), "cell_type", drop = TRUE])
  names(cell_types) <- colnames(auc_matrix)
  states <- get_all_vd2_states(cell_types, preferred_states = states)
  present_states <- states[states %in% unique(cell_types)]
  if (!"ZOL FOXP3+ Vd2" %in% present_states || length(present_states) < 2L) {
    message("[SKIP] FOXP3-related Vd2 function-gene analysis needs ZOL FOXP3+ Vd2 and at least one other Vd2 state.")
    return(NULL)
  }
  target_cells <- names(cell_types)[cell_types %in% present_states]
  target_groups <- factor(cell_types[target_cells], levels = states)
  names(target_groups) <- target_cells
  target_group_values <- as.character(target_groups)
  names(target_group_values) <- target_cells
  gene_function_map <- get_gene_function_map(gene_sets)
  expression_matrix <- get_expression_matrix(
    seurat_obj = seurat_obj,
    assay = assay,
    layer = layer,
    features = gene_function_map$gene,
    cells = target_cells
  )
  expression_summary <- summarise_function_gene_expression(
    expression_matrix,
    target_group_values,
    gene_function_map
  )
  delta_table <- calculate_function_gene_delta(expression_summary, ident_1 = "ZOL FOXP3+ Vd2")

  list(
    cells = target_cells,
    groups = target_groups,
    states = present_states,
    expression_matrix = expression_matrix,
    expression_summary = expression_summary,
    delta_table = delta_table,
    heatmap = make_function_gene_heatmap(expression_summary, states = states),
    dotplot = plot_function_gene_dotplot(
      expression_summary,
      seurat_obj = seurat_obj,
      cells = target_cells,
      states = states,
      gene_sets = gene_sets
    )
  )
}
