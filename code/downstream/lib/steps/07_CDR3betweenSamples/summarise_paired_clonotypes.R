# Group-level frequencies pool eligible cells; sample-level results remain primary.
summarise_paired_clonotypes <- function(prepared, column = "sample_name") {
  if (!column %in% c("sample_name", "group")) stop("Unknown paired-clonotype grouping")
  pairs <- prepared$pairs
  sets <- unique(as.character(if (!is.null(prepared$samples)) prepared$samples[[column]] else prepared$audit[[column]]))
  totals <- lapply(sets, function(set) {
    current <- prepared$audit[as.character(prepared$audit[[column]]) == set, , drop = FALSE]
    data.frame(set = set, total_final_cells = nrow(current), paired_cells = sum(current$included_pair),
      multichain_cells = sum(current$pairing_status == "Multiple productive CDR3 sequences"),
      missing_chain_cells = sum(current$pairing_status == "Missing productive chain"), stringsAsFactors = FALSE)
  })
  totals <- do.call(rbind, totals)
  totals$percent_paired <- ifelse(totals$total_final_cells > 0,
    100 * totals$paired_cells / totals$total_final_cells, NA_real_)
  if (!nrow(pairs)) {
    counts <- data.frame(set = character(), clonotype = character(), CDR3_delta = character(),
      CDR3_gamma = character(), cells = integer(), paired_cells = integer(), percent_paired_cells = numeric())
  } else {
    counts <- pairs %>% group_by(set = .data[[column]], clonotype, CDR3_delta, CDR3_gamma) %>%
      summarise(cells = n(), .groups = "drop") %>% as.data.frame()
    counts$set <- as.character(counts$set)
    counts$paired_cells <- totals$paired_cells[match(counts$set, totals$set)]
    counts$percent_paired_cells <- 100 * counts$cells / counts$paired_cells
  }
  list(counts = counts, totals = totals, membership = unique(counts[c("set", "clonotype")]))
}
