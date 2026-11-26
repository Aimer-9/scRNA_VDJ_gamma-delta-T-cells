calculate_hallmark_delta <- function(scores, groups, ident_1, ident_2, comparison_name) {
  names(groups) <- colnames(scores)
  common_cells <- intersect(colnames(scores), names(groups))
  scores <- scores[, common_cells, drop = FALSE]
  groups <- setNames(as.character(groups[common_cells]), common_cells)
  ident_1_cells <- names(groups)[!is.na(groups) & groups == ident_1]
  ident_2_cells <- names(groups)[!is.na(groups) & groups == ident_2]
  if (length(ident_1_cells) == 0 || length(ident_2_cells) == 0) {
    message(
      "[SKIP] Missing cells for comparison: ", ident_1, " vs ", ident_2,
      " (", ident_1, "=", length(ident_1_cells), ", ",
      ident_2, "=", length(ident_2_cells), ")"
    )
    return(tibble(
      comparison = character(),
      pathway = character(),
      ident_1 = character(),
      ident_2 = character(),
      mean_ident_1 = numeric(),
      mean_ident_2 = numeric(),
      n_ident_1 = integer(),
      n_ident_2 = integer(),
      delta = numeric(),
      abs_delta = numeric(),
      higher_in = character()
    ))
  }

  tibble(
    comparison = comparison_name,
    pathway = rownames(scores),
    ident_1 = ident_1,
    ident_2 = ident_2,
    mean_ident_1 = rowMeans(scores[, ident_1_cells, drop = FALSE]),
    mean_ident_2 = rowMeans(scores[, ident_2_cells, drop = FALSE]),
    n_ident_1 = length(ident_1_cells),
    n_ident_2 = length(ident_2_cells)
  ) %>%
    mutate(
      delta = mean_ident_1 - mean_ident_2,
      abs_delta = abs(delta),
      higher_in = ifelse(delta >= 0, ident_1, ident_2)
    ) %>%
    arrange(desc(abs_delta), pathway)
}
