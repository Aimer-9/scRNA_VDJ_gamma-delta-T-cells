make_sox4_associations <- function(
  auc_matrix,
  seurat_obj,
  groups,
  regulons_csv,
  adj_tsv,
  assay,
  layer,
  top_targets
) {
  sox4_regulon <- choose_tf_regulon(auc_matrix, "SOX4")
  if (is.na(sox4_regulon)) {
    message("[SKIP] SOX4 regulon was not detected in AUCell matrix.")
    return(list(
      sox4_regulon = NA_character_,
      target_table = tibble(),
      expression_matrix = matrix(numeric(), nrow = 0L, ncol = ncol(auc_matrix))
    ))
  }

  regulon_targets <- read_sox4_regulon_targets(regulons_csv, sox4_regulon)
  adjacency_targets <- read_sox4_adjacencies(adj_tsv)
  target_table <- full_join(
    regulon_targets %>% mutate(in_regulon = TRUE),
    adjacency_targets %>% mutate(in_adjacencies = TRUE),
    by = "target",
    suffix = c("_regulon", "_adjacency")
  ) %>%
    mutate(
      in_regulon = ifelse(is.na(in_regulon), FALSE, in_regulon),
      in_adjacencies = ifelse(is.na(in_adjacencies), FALSE, in_adjacencies),
      importance = ifelse(is.na(importance), 0, importance)
    )

  if (nrow(target_table) == 0L) {
    message("[SKIP] No SOX4 target genes found in regulons/adjacencies outputs.")
    return(list(
      sox4_regulon = sox4_regulon,
      target_table = tibble(),
      expression_matrix = matrix(numeric(), nrow = 0L, ncol = ncol(auc_matrix))
    ))
  }

  expression_matrix <- get_expression_matrix(
    seurat_obj,
    assay,
    layer,
    target_table$target,
    colnames(auc_matrix)
  )
  present_targets <- rownames(expression_matrix)
  if (length(present_targets) == 0L) {
    message("[SKIP] SOX4 target genes were not present in the selected expression assay/layer.")
    return(list(
      sox4_regulon = sox4_regulon,
      target_table = target_table,
      expression_matrix = expression_matrix
    ))
  }

  sox4_auc <- as.numeric(auc_matrix[sox4_regulon, colnames(expression_matrix)])
  names(sox4_auc) <- colnames(expression_matrix)
  group_levels <- unique(groups[colnames(expression_matrix)])

  association_table <- bind_rows(lapply(present_targets, function(target) {
    expression <- dense_feature_vector(expression_matrix, target)
    bind_rows(lapply(group_levels, function(group_name) {
      cells <- names(groups)[groups == group_name]
      cells <- intersect(cells, colnames(expression_matrix))
      rho <- safe_cor(sox4_auc[cells], expression[cells])
      tibble(
        target = target,
        group = group_name,
        n_cells = length(cells),
        mean_expression = mean(expression[cells]),
        mean_sox4_auc = mean(sox4_auc[cells]),
        spearman_rho = rho,
        direction = case_when(
          is.na(rho) ~ "not_estimated",
          rho > 0 ~ "promotion_association",
          rho < 0 ~ "inhibition_association",
          TRUE ~ "neutral"
        )
      )
    }))
  })) %>%
    left_join(target_table, by = "target") %>%
    group_by(target) %>%
    mutate(
      max_abs_rho = max(abs(spearman_rho), na.rm = TRUE),
      max_mean_expression = max(mean_expression, na.rm = TRUE)
    ) %>%
    ungroup() %>%
    mutate(
      max_abs_rho = ifelse(is.infinite(max_abs_rho), NA_real_, max_abs_rho),
      plot_score = coalesce(max_abs_rho, 0) + log1p(importance)
    ) %>%
    arrange(desc(plot_score), desc(max_mean_expression), target)

  selected_targets <- association_table %>%
    distinct(target, plot_score, max_mean_expression) %>%
    slice_head(n = top_targets) %>%
    pull(target)

  list(
    sox4_regulon = sox4_regulon,
    target_table = association_table %>%
      mutate(selected_for_plot = target %in% selected_targets),
    expression_matrix = expression_matrix[selected_targets, , drop = FALSE]
  )
}
