run_tcr_coverage <- function(prepared, min_cells = 100L, enabled = TRUE, seed = 1234L, repeats = 100L,
                             min_samples_per_group = 1L) {
  # iNEXT abundance estimates require one unambiguous clone per contributing
  # cell. Multisequence cells are retained in rarefaction but excluded here.
  available <- isTRUE(enabled) && requireNamespace("iNEXT", quietly = TRUE)
  if (isTRUE(enabled) && !available) message("[SKIP] Coverage-standardized diversity requires optional iNEXT; cell-based rarefaction remains available.")
  status <- list()
  estimates <- list()
  for (type in c("TRD", "TRG", "TRD_TRG_pair")) {
    pools <- Filter(function(x) x$chain == type, prepared$pools)
    counts <- lapply(pools, function(pool) {
      calls <- pool$calls[lengths(pool$calls) == 1L]
      tabulate(as.integer(unlist(calls, use.names = FALSE)), nbins = length(pool$clone_names))
    })
    counts <- lapply(counts, function(x) x[x > 0])
    counts <- counts[vapply(counts, sum, numeric(1)) >= min_cells]
    if (length(counts)) {
      conditions <- vapply(pools[names(counts)], function(pool) pool$group, character(1))
      condition_counts <- table(conditions)
      counts <- counts[as.integer(condition_counts[conditions]) >= min_samples_per_group]
    }
    reason <- if (!enabled) "Disabled by parameters" else if (!available) "Optional iNEXT package not installed" else if (!length(counts)) "No samples meet cell-count and condition-inclusion criteria" else "Available"
    status[[type]] <- data.frame(chain = type, status = reason, eligible_samples = length(counts),
      min_samples_per_group = min_samples_per_group, target_coverage = NA_real_)
    if (!available || !length(counts)) next
    # Isolate this optional stochastic procedure from the rest of the run.
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
    result <- tryCatch({
      set.seed(seed)
      info <- iNEXT::DataInfo(counts, datatype = "abundance")
      coverage <- min(info$SC)
      values <- iNEXT::estimateD(counts, datatype = "abundance", base = "coverage",
        level = coverage, q = c(0, 1, 2), nboot = repeats, conf = .95)
      values$chain <- type
      if ("Assemblage" %in% names(values)) {
        values$sample_name <- sub("::.*$", "", as.character(values$Assemblage))
        sample_info <- prepared$audit[prepared$audit$chain == type, , drop = FALSE]
        values$group <- sample_info$group[match(values$sample_name, sample_info$sample_name)]
      }
      values$target_coverage <- coverage
      values$unit <- "Unambiguous receptor-bearing cells; q=1 is exp(Shannon), q=2 inverse Simpson"
      list(values = values, coverage = coverage)
    }, error = function(e) e, finally = {
      if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
      else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
    })
    if (inherits(result, "error")) status[[type]]$status <- paste("Unavailable:", conditionMessage(result))
    else {
      status[[type]]$target_coverage <- result$coverage
      estimates[[type]] <- result$values
    }
  }
  list(status = do.call(rbind, status), estimates = if (length(estimates)) do.call(rbind, estimates) else
    data.frame(chain = character(), Assemblage = character(), Order.q = integer(), qD = numeric(),
      qD.LCL = numeric(), qD.UCL = numeric(), target_coverage = numeric()))
}
