make_vd2_effector_comparison <- function(
  auc_matrix,
  seurat_obj,
  states = vd2_effector_compare_states,
  curated_tfs = vd2_effector_curated_tfs,
  top_n = 30L
) {
  if (!"cell_type" %in% colnames(seurat_obj@meta.data)) {
    message("[SKIP] Seurat metadata has no cell_type column for Vd2 effector pySCENIC comparison.")
    return(NULL)
  }

  cell_types <- as.character(seurat_obj@meta.data[colnames(auc_matrix), "cell_type", drop = TRUE])
  names(cell_types) <- colnames(auc_matrix)
  present_states <- states[states %in% unique(cell_types)]
  if (length(present_states) < 2L) {
    message(
      "[SKIP] Need at least two target Vd2 states for pySCENIC comparison. Present: ",
      paste(present_states, collapse = ", ")
    )
    return(NULL)
  }

  target_cells <- names(cell_types)[cell_types %in% present_states]
  target_auc <- auc_matrix[, target_cells, drop = FALSE]
  target_groups <- factor(cell_types[target_cells], levels = states)
  target_groups <- droplevels(target_groups)
  names(target_groups) <- target_cells

  summary_result <- summarise_regulons(target_auc, as.character(target_groups))
  curated_table <- make_curated_tf_annotations() %>%
    filter(tf %in% curated_tfs) %>%
    match_curated_regulons(rownames(target_auc)) %>%
    filter(detected)
  curated_regulons <- curated_table$matched_regulon
  variable_regulons <- summary_result$top_regulons[
    seq_len(min(top_n, length(summary_result$top_regulons)))
  ]
  selected_regulons <- unique(c(curated_regulons, variable_regulons))
  selected_regulons <- selected_regulons[selected_regulons %in% rownames(target_auc)]
  if (length(selected_regulons) == 0L) {
    message("[SKIP] No regulons available for Vd2 effector pySCENIC comparison.")
    return(NULL)
  }

  labels <- tibble(
    regulon = selected_regulons,
    tf = get_regulon_tf(selected_regulons)
  ) %>%
    mutate(
      display_label = ifelse(tf %in% curated_table$tf, paste0(tf, " *"), tf),
      display_label = make.unique(display_label)
    )
  heatmap_matrix <- summary_result$zscore[selected_regulons, levels(target_groups), drop = FALSE]
  rownames(heatmap_matrix) <- labels$display_label

  dotplot_data <- make_dotplot_data(target_auc, as.character(target_groups), selected_regulons) %>%
    left_join(labels, by = "regulon") %>%
    mutate(
      group = factor(group, levels = states),
      tf = factor(tf, levels = rev(unique(labels$tf)))
    )

  pairwise_comparisons <- list(
    zol_effector_vs_pan_effector = c("ZOL Effector Vd2", "PAN Effector Vd2"),
    zol_foxp3_vs_pan_effector = c("ZOL FOXP3+ Vd2", "PAN Effector Vd2"),
    zol_foxp3_vs_zol_effector = c("ZOL FOXP3+ Vd2", "ZOL Effector Vd2")
  )
  delta_table <- bind_rows(lapply(names(pairwise_comparisons), function(comparison_name) {
    comparison <- pairwise_comparisons[[comparison_name]]
    ident_1 <- comparison[[1]]
    ident_2 <- comparison[[2]]
    if (!all(c(ident_1, ident_2) %in% as.character(target_groups))) {
      return(tibble())
    }
    ident_1_cells <- names(target_groups)[as.character(target_groups) == ident_1]
    ident_2_cells <- names(target_groups)[as.character(target_groups) == ident_2]
    tibble(
      comparison = comparison_name,
      regulon = rownames(target_auc),
      tf = get_regulon_tf(rownames(target_auc)),
      ident_1 = ident_1,
      ident_2 = ident_2,
      mean_ident_1 = rowMeans(target_auc[, ident_1_cells, drop = FALSE]),
      mean_ident_2 = rowMeans(target_auc[, ident_2_cells, drop = FALSE]),
      n_ident_1 = length(ident_1_cells),
      n_ident_2 = length(ident_2_cells)
    ) %>%
      mutate(
        delta = mean_ident_1 - mean_ident_2,
        abs_delta = abs(delta),
        higher_in = ifelse(delta >= 0, ident_1, ident_2),
        curated = tf %in% curated_tfs
      )
  })) %>%
    arrange(comparison, desc(curated), desc(abs_delta), regulon)

  top_delta_regulons <- delta_table %>%
    group_by(comparison) %>%
    slice_max(order_by = abs_delta, n = 12, with_ties = FALSE) %>%
    ungroup() %>%
    distinct(regulon)

  list(
    states = levels(target_groups),
    cells = target_cells,
    selected_regulons = selected_regulons,
    curated_table = curated_table,
    heatmap_matrix = heatmap_matrix,
    dotplot_data = dotplot_data,
    delta_table = delta_table,
    delta_plot_data = delta_table %>% semi_join(top_delta_regulons, by = "regulon")
  )
}
