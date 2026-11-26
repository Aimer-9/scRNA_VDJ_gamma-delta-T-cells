# Matched, productive-VDJ-defined Vd1/Vd2 comparisons; exclude dual-call cells.
compare_unexpanded_lineage_diversity <- function(annotation, metadata,
    seed = 1234L, repeats = 100L, min_cells = 200L, depths = NULL) {
  for (value in list(seed, repeats, min_cells))
    if (length(value) != 1L || !is.finite(value) || value < 1 || value != floor(value))
      stop("Seed, repeats and minimum cells must be positive integers")
  types <- c("TRD", "TRG", "TRD_TRG_pair")
  if (!is.null(depths) && (is.null(names(depths)) || anyDuplicated(names(depths)) ||
      any(!names(depths) %in% types) || any(!is.finite(depths)) || any(depths < 1) || any(depths != floor(depths))))
    stop("Unexpanded comparison depths must be positive named receptor depths")
  empty <- list(membership = data.frame(), eligibility = data.frame(), full_metrics = data.frame(),
    replicates = data.frame(), standardized = data.frame(), paired_differences = data.frame(), depths = data.frame())
  if (!"group" %in% names(metadata)) stop("Missing Unexpanded sample metadata")
  if (!any(as.character(metadata$group) %in% "Unexpanded")) return(empty)
  strata <- prepare_vdj_lineages(annotation, metadata, groups = "Unexpanded")
  empty$membership <- strata$cells[strata$cells$in_condition_scope, , drop = FALSE]
  mapping <- expand.grid(original_sample = as.character(strata$sample_reference$sample_name),
    lineage = c("Vd1", "Vd2"), stringsAsFactors = FALSE)
  mapping$stratum_id <- paste0("Unexpanded_stratum_", seq_len(nrow(mapping)))
  prepared <- list(pools = list(), audit = data.frame())
  for (lineage in c("Vd1", "Vd2")) {
    reference <- mapping[mapping$lineage == lineage, , drop = FALSE]
    selected <- annotation[annotation$barcode %in% strata$cell_sets[[lineage]], , drop = FALSE]
    selected$sample_name <- reference$stratum_id[match(as.character(selected$sample_name), reference$original_sample)]
    selected$group <- rep(lineage, nrow(selected))
    population <- prepare_tcr_rarefaction(selected,
      data.frame(sample_name = reference$stratum_id, group = lineage))
    prepared$pools <- c(prepared$pools, population$pools)
    prepared$audit <- rbind(prepared$audit, population$audit)
  }
  audit <- prepared$audit
  audit$original_sample <- mapping$original_sample[match(audit$sample_name, mapping$stratum_id)]
  audit$lineage <- audit$group
  audit$included_comparison <- FALSE
  audit$target_cells <- NA_integer_
  audit$exclusion_reason <- "Other lineage does not meet the cell-count/depth minimum"
  targets <- setNames(rep(NA_integer_, length(types)), types)
  for (type in types) {
    rows <- which(audit$chain == type)
    requested <- if (!is.null(depths) && type %in% names(depths)) depths[[type]] else NULL
    eligible <- audit$unique_cells[rows] >= min_cells
    if (!is.null(requested)) eligible <- eligible & audit$unique_cells[rows] >= requested
    a <- audit$original_sample[rows[eligible & audit$lineage[rows] == "Vd1"]]
    b <- audit$original_sample[rows[eligible & audit$lineage[rows] == "Vd2"]]
    matched <- intersect(a, b)
    keep <- rows[audit$original_sample[rows] %in% matched]
    if (length(keep)) {
      target <- if (is.null(requested)) min(audit$unique_cells[keep]) else requested
      targets[type] <- target
      audit$target_cells[rows] <- target
      audit$included_comparison[keep] <- TRUE
      audit$exclusion_reason[keep] <- ""
    }
    audit$exclusion_reason[rows[audit$unique_cells[rows] < min_cells]] <- "Below minimum eligible-cell count"
    if (!is.null(requested)) audit$exclusion_reason[rows[audit$unique_cells[rows] >= min_cells &
      audit$unique_cells[rows] < requested]] <- "Insufficient cells for requested depth"
  }
  audit$min_cells <- min_cells; audit$seed <- seed; audit$repeats <- repeats
  convert <- function(data) {
    if (!nrow(data)) return(data)
    index <- match(data$sample_name, mapping$stratum_id)
    data$stratum_id <- data$sample_name
    data$sample_name <- mapping$original_sample[index]
    data$lineage <- mapping$lineage[index]
    data$group <- rep("Unexpanded", nrow(data))
    data$classification_basis <- rep("Productive TRDV1-only/TRDV2-only contigs; dual calls excluded", nrow(data))
    data
  }
  empty$eligibility <- convert(audit)
  empty$depths <- data.frame(chain = names(targets), sampled_cells = unname(targets),
    matched_samples = vapply(types, function(type) length(unique(audit$original_sample[
      audit$chain == type & audit$included_comparison])), integer(1)), stringsAsFactors = FALSE)
  if (!any(audit$included_comparison)) return(empty)
  subset_audit <- prepared$audit[audit$included_comparison, , drop = FALSE]
  pool_ids <- paste(subset_audit$sample_name, subset_audit$chain, sep = "::")
  result <- run_tcr_rarefaction(list(audit = subset_audit, pools = prepared$pools[pool_ids]),
    seed = seed, repeats = repeats, min_cells = min_cells, depths = targets[is.finite(targets)], curve_points = 2L)
  empty$full_metrics <- convert(result$full)
  empty$replicates <- convert(result$draws)
  empty$standardized <- convert(result$standardized)
  data <- empty$standardized
  data <- data[data$metric %in% c("richness", "shannon", "gini"), , drop = FALSE]
  columns <- c("sample_name", "chain", "metric", "sampled_cells", "median", "lower", "upper")
  paired <- merge(data[data$lineage == "Vd1", columns], data[data$lineage == "Vd2", columns],
    by = c("sample_name", "chain", "metric", "sampled_cells"), suffixes = c("_Vd1", "_Vd2"))
  paired$Vd2_minus_Vd1 <- paired$median_Vd2 - paired$median_Vd1
  paired$interpretation <- rep("Difference of sample medians; descriptive within-sample comparison", nrow(paired))
  empty$paired_differences <- paired
  empty
}
