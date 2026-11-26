# Equal weight per biological sample: mean of Unexpanded common-depth medians.
normalise_rarefaction_to_baseline <- function(result, baseline_group = "Unexpanded") {
  data <- result$standardized
  if (!nrow(data)) {
    return(data.frame(sample_name = character(), group = character(), chain = character(),
      metric = character(), median = numeric(), baseline_mean = numeric(),
      baseline_samples = integer(), ratio_to_unexpanded = numeric(), ratio_status = character()))
  }
  data <- data[data$metric %in% c("richness", "shannon", "gini"), , drop = FALSE]
  if (anyDuplicated(data[c("sample_name", "chain", "metric")]))
    stop("Baseline ratios require one standardized estimate per sample, receptor, and metric")
  data$baseline_mean <- NA_real_
  data$baseline_samples <- 0L
  data$ratio_to_unexpanded <- NA_real_
  data$ratio_status <- "Missing Unexpanded baseline"
  strata <- split(seq_len(nrow(data)), interaction(data$chain, data$metric, drop = TRUE))
  for (rows in strata) {
    baseline <- rows[as.character(data$group[rows]) == baseline_group & is.finite(data$median[rows])]
    if (!length(baseline)) next
    reference <- mean(data$median[baseline])
    data$baseline_mean[rows] <- reference
    data$baseline_samples[rows] <- length(baseline)
    if ("sampled_cells" %in% names(data) && length(unique(data$sampled_cells[rows])) != 1L) {
      data$ratio_status[rows] <- "Inconsistent sampling depths"
    } else if (reference <= 0) {
      data$ratio_status[rows] <- "Zero or negative Unexpanded baseline"
    } else {
      data$ratio_to_unexpanded[rows] <- data$median[rows] / reference
      data$ratio_status[rows] <- ifelse(is.finite(data$ratio_to_unexpanded[rows]), "OK", "Nonfinite sample estimate")
    }
  }
  data
}
