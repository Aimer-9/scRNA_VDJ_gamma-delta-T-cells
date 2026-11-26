run_tcr_rarefaction <- function(prepared, seed = 1234L, repeats = 100L,
                                min_cells = 100L, depths = NULL, curve_points = 10L,
                                min_samples_per_group = 1L) {
  for (value in list(seed, repeats, min_cells, curve_points, min_samples_per_group)) {
    if (length(value) != 1L || !is.finite(value) || value != floor(value) || value < 1)
      stop("Rarefaction seed, repeats, cell/sample minimums, and curve_points must be positive integers")
  }
  types <- c("TRD", "TRG", "TRD_TRG_pair")
  if (!is.null(depths) && (is.null(names(depths)) || anyDuplicated(names(depths)) ||
      any(!names(depths) %in% types) || any(!is.finite(depths)) || any(depths < 1) || any(depths != floor(depths))))
    stop("Rarefaction depths must be positive named integers for TRD, TRG, or TRD_TRG_pair")
  # Do not change randomness used by existing downstream figures/calculations.
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) previous_seed <- get(".Random.seed", envir = .GlobalEnv)
  previous_kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(previous_kind))
    if (had_seed) assign(".Random.seed", previous_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  })
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)
  audit <- prepared$audit
  audit$target_cells <- NA_integer_
  audit$group_eligible_samples <- 0L
  audit$group_included <- FALSE
  for (type in types) {
    rows <- audit$chain == type
    requested <- if (!is.null(depths) && type %in% names(depths)) depths[[type]] else NULL
    candidate <- rows & audit$unique_cells >= min_cells
    if (!is.null(requested)) candidate <- candidate & audit$unique_cells >= requested
    group_counts <- table(audit$group[candidate])
    eligible_n <- as.integer(group_counts[match(audit$group[rows], names(group_counts))])
    eligible_n[is.na(eligible_n)] <- 0L
    audit$group_eligible_samples[rows] <- eligible_n
    audit$group_included[rows] <- eligible_n >= min_samples_per_group
    available <- audit$unique_cells[candidate & audit$group_included]
    target <- if (!is.null(requested)) requested else if (length(available)) min(available) else NA_integer_
    audit$target_cells[rows] <- target
  }
  audit$included_standardized <- !is.na(audit$target_cells) & audit$unique_cells >= min_cells &
    audit$unique_cells >= audit$target_cells & audit$group_included
  audit$exclusion_reason <- ifelse(audit$included_standardized, "", ifelse(audit$unique_cells < min_cells,
    "Below minimum eligible-cell count", ifelse(!audit$group_included,
      "Too few eligible samples in this condition", "Insufficient cells for requested depth")))
  audit$min_cells <- min_cells
  audit$min_samples_per_group <- min_samples_per_group
  audit$standardized_cells <- ifelse(audit$included_standardized, audit$target_cells, NA_integer_)
  audit$percent_cells_sampled <- ifelse(audit$included_standardized,
    100 * audit$target_cells / audit$unique_cells, NA_real_)
  audit$coverage_eligible_unambiguous <- audit$unambiguous_cells >= min_cells
  audit$seed <- seed
  audit$repeats <- repeats
  full <- draws <- list()
  for (id in names(prepared$pools)) {
    pool <- prepared$pools[[id]]
    n <- length(pool$calls)
    k <- length(pool$clone_names)
    counts <- tabulate(as.integer(unlist(pool$calls, use.names = FALSE)), nbins = k)
    metrics <- tcr_metrics_from_counts(counts)
    full[[id]] <- data.frame(sample_name = pool$sample_name, group = pool$group, chain = pool$chain,
      unique_cells = n, cell_cdr3_memberships = sum(counts), as.list(metrics), stringsAsFactors = FALSE)
    if (!n) next
    target <- audit$target_cells[audit$sample_name == pool$sample_name & audit$chain == pool$chain]
    grid <- sort(unique(c(1L, n, as.integer(round(seq(1, n, length.out = curve_points))))))
    if (!is.na(target) && target <= n) grid <- sort(unique(c(grid, target)))
    values <- matrix(NA_real_, nrow = repeats * length(grid), ncol = length(metrics),
      dimnames = list(NULL, names(metrics)))
    membership_counts <- numeric(nrow(values))
    counter <- 0L
    for (iteration in seq_len(repeats)) {
      permutation <- sample.int(n)
      for (depth in grid) {
        sampled_counts <- if (depth == n) counts else tabulate(
          as.integer(unlist(pool$calls[permutation[seq_len(depth)]], use.names = FALSE)), nbins = k)
        counter <- counter + 1L
        values[counter, ] <- tcr_metrics_from_counts(sampled_counts)
        membership_counts[counter] <- sum(sampled_counts)
      }
    }
    draws[[id]] <- data.frame(sample_name = pool$sample_name, group = pool$group,
      chain = pool$chain, sampled_cells = rep(grid, times = repeats),
      iteration = rep(seq_len(repeats), each = length(grid)),
      cell_cdr3_memberships = membership_counts, values, stringsAsFactors = FALSE)
  }
  full <- do.call(rbind, full)
  rownames(full) <- NULL
  draws <- if (length(draws)) do.call(rbind, draws) else data.frame()
  summaries <- list()
  if (nrow(draws)) {
    metric_names <- names(tcr_metrics_from_counts(1))
    keys <- interaction(draws$sample_name, draws$chain, draws$sampled_cells, drop = TRUE)
    summaries <- lapply(split(seq_len(nrow(draws)), keys), function(i) {
      info <- draws[i[1], c("sample_name", "group", "chain", "sampled_cells"), drop = FALSE]
      do.call(rbind, lapply(metric_names, function(metric) {
        values <- draws[[metric]][i]
        data.frame(info, metric = metric, mean = mean(values), median = median(values),
          lower = unname(quantile(values, .025)), upper = unname(quantile(values, .975)),
          repeats = length(values), interval_type = "Central 95% of cell-subsampling draws; not a biological CI")
      }))
    })
  }
  summary <- if (length(summaries)) do.call(rbind, summaries) else data.frame()
  if (nrow(summary)) {
    index <- match(paste(summary$sample_name, summary$chain), paste(audit$sample_name, audit$chain))
    standardized <- summary[audit$included_standardized[index] & summary$sampled_cells == audit$target_cells[index], , drop = FALSE]
    full_index <- match(paste(standardized$sample_name, standardized$chain), paste(full$sample_name, full$chain))
    standardized$full_value <- vapply(seq_len(nrow(standardized)), function(i)
      full[[standardized$metric[i]]][full_index[i]], numeric(1))
    standardized$full_unique_cells <- full$unique_cells[full_index]
  } else standardized <- data.frame()
  grouped <- split(seq_len(nrow(audit)), interaction(audit$group, audit$chain, drop = TRUE))
  group_audit <- do.call(rbind, lapply(grouped, function(i) {
    data.frame(group = audit$group[i[1]], chain = audit$chain[i[1]],
      total_samples = length(i), samples_with_cells = sum(audit$unique_cells[i] > 0),
      eligible_samples = audit$group_eligible_samples[i[1]],
      included_samples = sum(audit$included_standardized[i]),
      included_standardized = any(audit$included_standardized[i]),
      min_cells = min_cells, min_samples_per_group = min_samples_per_group,
      exclusion_reason = if (any(audit$included_standardized[i])) "" else if (!any(audit$unique_cells[i] > 0))
        "No eligible receptor-bearing cells in this population" else if (audit$group_eligible_samples[i[1]] == 0)
        "No sample meets the cell-count/depth minimum" else "Too few qualifying samples for the condition minimum")
  }))
  list(audit = audit, group_audit = group_audit, full = full, draws = draws, summary = summary, standardized = standardized)
}
