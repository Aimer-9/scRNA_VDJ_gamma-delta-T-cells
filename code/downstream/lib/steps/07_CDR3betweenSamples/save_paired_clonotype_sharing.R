save_paired_clonotype_sharing <- function(annotation, metadata, max_clonotypes = 20L,
    min_shared_sets = 2L, max_intersections = 40L, overwrite = FALSE, by_lineage = TRUE) {
  for (value in list(max_clonotypes, min_shared_sets, max_intersections))
    if (!is.null(value) && (length(value) != 1L || !is.finite(value) || value < 1 || value != as.integer(value)))
      stop("Paired sharing display limits must be positive integers or NULL")
  if (by_lineage && !"v_gene" %in% names(annotation))
    stop("Lineage-specific paired sharing requires VDJ v_gene annotations")
  prepared <- prepare_paired_clonotypes(annotation, metadata)
  write.csv(prepared$audit, file.path(table_dir, "paired_clonotype_cell_pairing_audit.csv"), row.names = FALSE)
  write.csv(prepared$pairs, file.path(table_dir, "paired_clonotype_cell_membership.csv"), row.names = FALSE)
  results <- list()
  strata <- c("All", if (by_lineage) c("Vd1", "Vd2"))
  for (lineage in strata) {
    current <- prepared
    if (lineage != "All") {
      current$pairs <- prepared$pairs[prepared$pairs$lineage == lineage, , drop = FALSE]
      current$audit <- prepared$audit[prepared$audit$lineage == lineage, , drop = FALSE]
    }
    suffix <- if (lineage == "All") "" else paste0("_", lineage)
    title_suffix <- if (lineage == "All") "" else if (lineage == "Vd1") " (Vδ1)" else " (Vδ2)"
    for (column in c("sample_name", "group")) {
    scope <- if (column == "sample_name") "samples" else "groups"
    order <- if (column == "sample_name") sample_name_levels else group_levels
    summary <- summarise_paired_clonotypes(current, column)
    intersections <- summarise_paired_intersections(summary, order)
    prefix <- paste0("paired_clonotype_", scope)
    write.csv(summary$counts, file.path(table_dir, paste0(prefix, "_frequencies", suffix, ".csv")), row.names = FALSE)
    write.csv(summary$totals, file.path(table_dir, paste0(prefix, "_pairing_summary", suffix, ".csv")), row.names = FALSE)
    write.csv(intersections, file.path(table_dir, paste0(prefix, "_exact_intersections", suffix, ".csv")), row.names = FALSE)
    heatmap <- plot_paired_clonotype_heatmap(summary, order, max_clonotypes, min_shared_sets,
      title = paste0("Shared CDR3δ–CDR3γ pairs between ", scope, title_suffix))
    nrows <- if (is.data.frame(heatmap$data)) length(unique(heatmap$data$clonotype)) else 0L
    save_plot(heatmap, paste0(prefix, "_heatmap", suffix), 16, max(7, nrows * .55 + 3),
      overwrite = overwrite, fit = FALSE)
    upset <- plot_paired_clonotype_upset(summary, intersections, order, max_intersections,
      title = paste0("Paired CDR3δ–CDR3γ sharing between ", scope, title_suffix))
    shown <- if (is.null(max_intersections)) nrow(intersections) else min(max_intersections, nrow(intersections))
    save_plot(upset, paste0(prefix, "_upset", suffix), max(12, shown * .32 + 4),
      max(8, nrow(summary$totals) * .35 + 5), overwrite = overwrite, fit = FALSE)
    results[[paste0(scope, suffix)]] <- summary
    }
  }
  invisible(results)
}
