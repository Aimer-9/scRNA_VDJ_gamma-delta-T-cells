# Directional percentages among the same top-N distinct CDR3 sets as count heatmaps.
summarise_directional_cdr3_sharing <- function(annotation, group_column, group_order, top_n = top_cdr3_n) {
  if (length(top_n) != 1L || !is.finite(top_n) || top_n < 1 || top_n != as.integer(top_n))
    stop("Top CDR3 count must be a positive integer")
  levels <- get_present_levels(annotation[[group_column]], group_order)
  selected <- summarise_top_cdr3(annotation, group_column, group_order, top_n = top_n)
  grid <- expand.grid(sample_a = levels, sample_b = levels, chain = c("TRD", "TRG"), stringsAsFactors = FALSE)
  grid$shared <- integer(nrow(grid)); grid$unique_a <- integer(nrow(grid)); grid$unique_b <- integer(nrow(grid))
  for (i in seq_len(nrow(grid))) {
    current <- selected[selected$chain == grid$chain[i], , drop = FALSE]
    a <- unique(as.character(current$cdr3[as.character(current$group_value) == grid$sample_a[i]]))
    b <- unique(as.character(current$cdr3[as.character(current$group_value) == grid$sample_b[i]]))
    grid$shared[i] <- length(intersect(a, b)); grid$unique_a[i] <- length(a); grid$unique_b[i] <- length(b)
  }
  grid$percent_a <- ifelse(grid$unique_a > 0, 100 * grid$shared / grid$unique_a, NA_real_)
  grid$percent_b <- ifelse(grid$unique_b > 0, 100 * grid$shared / grid$unique_b, NA_real_)
  grid$top_n <- rep(top_n, nrow(grid))
  grid
}
