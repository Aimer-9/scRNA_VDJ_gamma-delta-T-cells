tcr_metrics_from_counts <- function(counts) {
  counts <- as.numeric(counts[counts > 0])
  k <- length(counts)
  if (!k) return(c(richness = 0, shannon = NA_real_, simpson = NA_real_,
    inverse_simpson = NA_real_, gini = NA_real_, max_clone_fraction = NA_real_))
  p <- counts / sum(counts)
  sorted <- sort(counts)
  c(richness = k, shannon = -sum(p * log(p)), simpson = 1 - sum(p^2),
    inverse_simpson = 1 / sum(p^2),
    gini = if (k == 1L) 0 else sum((2 * seq_len(k) - k - 1) * sorted) / (k * sum(sorted)),
    max_clone_fraction = max(p))
}
