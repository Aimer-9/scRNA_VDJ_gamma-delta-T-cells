save_tcr_lineage_rarefaction <- function(annotation, metadata, vd1_types, vd2_types,
                                        groups = NULL, min_samples_per_group = 1L,
                                        seed = 1234L, repeats = 100L, min_cells = 100L,
                                        depths = NULL, curve_points = 10L, coverage = TRUE,
                                        overwrite = FALSE) {
  if (!is.null(depths) && (!is.list(depths) || is.null(names(depths)) ||
      anyDuplicated(names(depths)) || any(!names(depths) %in% c("Vd1", "Vd2"))))
    stop("Lineage depths must be NULL or a named list with Vd1/Vd2 entries")
  strata <- prepare_tcr_lineages(annotation, metadata, vd1_types, vd2_types, groups)
  write.csv(strata$cells, file.path(table_dir, "tcr_diversity_rarefaction_lineage_cell_membership.csv"), row.names = FALSE)
  results <- list()
  for (label in names(strata$cell_sets)) {
    selected <- annotation[annotation$barcode %in% strata$cell_sets[[label]], , drop = FALSE]
    lineage_depth <- if (is.null(depths)) NULL else depths[[label]]
    result <- save_tcr_rarefaction(selected, seed = seed, repeats = repeats, min_cells = min_cells,
      depths = lineage_depth, curve_points = curve_points, coverage = coverage, overwrite = overwrite,
      lineage = label, sample_reference = strata$sample_reference,
      min_samples_per_group = min_samples_per_group)
    result$audit$lineage <- label
    result$group_audit$lineage <- label
    # Replicate draw tables are already on disk; keep only compact lineage summaries.
    results[[label]] <- result[c("audit", "group_audit", "full", "standardized")]
  }
  write.csv(do.call(rbind, lapply(results, `[[`, "group_audit")),
    file.path(table_dir, "tcr_diversity_rarefaction_lineage_group_eligibility.csv"), row.names = FALSE)
  invisible(results)
}
