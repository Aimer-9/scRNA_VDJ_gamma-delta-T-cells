# Directional sharing of pooled distinct paired clonotypes, not cell frequencies.
summarise_baseline_paired_overlap <- function(prepared, baseline = "Unexpanded", cultures = c("Blank", "AB3", "ZOL", "PAN", "MSH2")) {
  if (length(baseline) != 1L || is.na(baseline) || !nzchar(baseline) ||
      !length(cultures) || anyNA(cultures) || any(!nzchar(cultures)) ||
      anyDuplicated(cultures) || baseline %in% cultures)
    stop("Supply one baseline and distinct non-baseline culture groups")
  pairs <- prepared$pairs
  if (!all(c("lineage", "group", "clonotype", "sample_name") %in% names(pairs)))
    stop("Missing paired-clonotype lineage/group metadata")
  rows <- list()
  for (lineage in c("Vd1", "Vd2")) {
    current <- pairs[pairs$lineage == lineage, , drop = FALSE]
    reference <- current[as.character(current$group) == baseline, , drop = FALSE]
    baseline_set <- unique(reference$clonotype)
    for (culture in cultures) {
      expanded <- current[as.character(current$group) == culture, , drop = FALSE]
      culture_set <- unique(expanded$clonotype)
      shared <- length(intersect(baseline_set, culture_set))
      denominators <- c(length(baseline_set), length(culture_set))
      rows[[length(rows) + 1L]] <- data.frame(lineage = lineage, baseline = baseline, culture = culture,
        denominator = c("Baseline", "Culture"), shared_clonotypes = shared,
        baseline_clonotypes = length(baseline_set), culture_clonotypes = length(culture_set),
        denominator_clonotypes = denominators,
        percentage = ifelse(denominators > 0, 100 * shared / denominators, NA_real_),
        baseline_samples_with_pairs = length(unique(reference$sample_name)),
        culture_samples_with_pairs = length(unique(expanded$sample_name)),
        baseline_paired_cells = nrow(reference), culture_paired_cells = nrow(expanded),
        count_basis = "Pooled distinct exact CDR3 delta-gamma amino-acid pairs; unrarefied",
        stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, rows)
}
