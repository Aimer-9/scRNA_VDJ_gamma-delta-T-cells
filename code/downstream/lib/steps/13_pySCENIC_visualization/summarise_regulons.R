# Summarize activity by the selected metadata group.
#
# mean_matrix:
#   Mean AUCell AUC for each regulon in each group.
# z_matrix:
#   Per-regulon z-score across group means. This highlights relative group
#   enrichment and should not be interpreted as an absolute activity value.
# specificity:
#   max(group z-score) - min(group z-score). Regulons with the largest range
#   are selected for plotting because they best distinguish the groups.
summarise_regulons <- function(auc_matrix, groups) {
  group_levels <- unique(groups)
  mean_matrix <- vapply(
    group_levels,
    function(group_name) rowMeans(auc_matrix[, groups == group_name, drop = FALSE]),
    numeric(nrow(auc_matrix))
  )
  if (is.null(dim(mean_matrix))) {
    mean_matrix <- matrix(mean_matrix, ncol = 1L)
  }
  rownames(mean_matrix) <- rownames(auc_matrix)
  colnames(mean_matrix) <- group_levels

  row_sd <- apply(mean_matrix, 1, sd)
  row_sd[is.na(row_sd) | row_sd == 0] <- 1
  z_matrix <- sweep(mean_matrix, 1, rowMeans(mean_matrix), "-")
  z_matrix <- sweep(z_matrix, 1, row_sd, "/")

  specificity <- apply(z_matrix, 1, function(x) max(x) - min(x))
  top_regulons <- names(sort(specificity, decreasing = TRUE))

  mean_stats <- as.data.frame(mean_matrix) %>%
    tibble::rownames_to_column("regulon") %>%
    pivot_longer(-regulon, names_to = "group", values_to = "mean_auc")
  z_stats <- as.data.frame(z_matrix) %>%
    tibble::rownames_to_column("regulon") %>%
    pivot_longer(-regulon, names_to = "group", values_to = "zscore")
  stats <- mean_stats %>%
    left_join(z_stats, by = c("regulon", "group")) %>%
    mutate(specificity = specificity[regulon])

  list(
    mean = mean_matrix,
    zscore = z_matrix,
    specificity = specificity,
    top_regulons = top_regulons,
    stats = stats
  )
}
