# Prepare the dot-plot summary. "Active" is defined descriptively as a cell
# whose AUC is above the global median for that regulon. This is not a formal
# AUCell binary threshold and is used only to provide a prevalence measure.
make_dotplot_data <- function(auc_matrix, groups, regulons) {
  thresholds <- apply(auc_matrix[regulons, , drop = FALSE], 1, median)
  bind_rows(lapply(regulons, function(regulon) {
    bind_rows(lapply(unique(groups), function(group_name) {
      values <- auc_matrix[regulon, groups == group_name]
      tibble(
        regulon = regulon,
        group = group_name,
        mean_auc = mean(values),
        percent_active = mean(values > thresholds[[regulon]]) * 100
      )
    }))
  }))
}
