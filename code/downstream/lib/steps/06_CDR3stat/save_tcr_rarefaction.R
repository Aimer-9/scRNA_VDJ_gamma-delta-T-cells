save_tcr_rarefaction <- function(annotation, seed = 1234L, repeats = 100L, min_cells = 100L,
                                depths = NULL, curve_points = 10L, coverage = TRUE, overwrite = FALSE,
                                lineage = NULL, sample_reference = NULL, min_samples_per_group = 1L) {
  prepared <- prepare_tcr_rarefaction(annotation, sample_reference)
  result <- run_tcr_rarefaction(prepared, seed, repeats, min_cells, depths, curve_points,
    min_samples_per_group = min_samples_per_group)
  coverage_result <- run_tcr_coverage(prepared, min_cells, coverage, seed, repeats,
    min_samples_per_group = min_samples_per_group)
  tables <- list(eligibility = result$audit, group_eligibility = result$group_audit,
    full_metrics = result$full, replicates = result$draws,
    summary = result$summary, standardized = result$standardized,
    coverage_status = coverage_result$status, coverage_standardized = coverage_result$estimates)
  suffix <- if (is.null(lineage)) "" else paste0("_", lineage)
  figure_name <- function(name) paste0(name, suffix)
  for (name in names(tables)) {
    if (!is.null(lineage)) tables[[name]]$lineage <- rep(lineage, nrow(tables[[name]]))
    write.csv(tables[[name]], file.path(table_dir,
      paste0("tcr_diversity_rarefaction", suffix, "_", name, ".csv")), row.names = FALSE)
  }
  selected_metrics <- c("richness", "shannon", "gini", "max_clone_fraction")
  label_metrics <- c(richness = "CDR3 richness", shannon = "Shannon diversity",
    gini = "Gini inequality", max_clone_fraction = "Largest clone fraction")
  style <- ggplot2::theme_bw(base_size = 12) + ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 60, hjust = 1), legend.position = "bottom")
  # Label each receptor's common sampling depth once, above its bars.
  depth_labels <- unique(result$audit[is.finite(result$audit$target_cells),
    c("chain", "target_cells"), drop = FALSE])
  depth_labels$label <- format(depth_labels$target_cells, big.mark = ",", trim = TRUE,
    scientific = FALSE)
  # Follow the shared sample order from top to bottom in every receptor panel.
  counts_data <- result$audit
  observed_samples <- unique(as.character(counts_data$sample_name))
  sample_order <- c(intersect(sample_name_levels, observed_samples),
    sort(setdiff(observed_samples, sample_name_levels)))
  counts_data$sample_name <- factor(counts_data$sample_name, levels = sample_order)
  counts_plot <- ggplot2::ggplot(counts_data, ggplot2::aes(unique_cells, sample_name, fill = group)) +
    ggplot2::geom_col() + ggplot2::facet_wrap(~chain, scales = "free_x", nrow = 1) + style +
    ggplot2::geom_vline(data = depth_labels, ggplot2::aes(xintercept = target_cells),
      linetype = 2, color = "red", na.rm = TRUE) +
    ggplot2::geom_label(data = depth_labels,
      ggplot2::aes(x = target_cells, y = Inf, label = label), inherit.aes = FALSE,
      color = "red", fill = "white", linewidth = 0, size = 4.3, vjust = 1.1,
      show.legend = FALSE) +
    ggplot2::scale_y_discrete(limits = function(x) rev(x),
      expand = ggplot2::expansion(add = c(.6, 1.6))) +
    ggplot2::labs(x = "Unique eligible cells", y = NULL, fill = "Condition",
      subtitle = "Dashed red line: common rarefaction depth; paired cells require one TRD and one TRG")
  if (exists("color_group", inherits = TRUE)) counts_plot <- counts_plot +
    ggplot2::scale_fill_manual(values = get("color_group", inherits = TRUE))
  counts_plot <- counts_plot + ggplot2::labs(title = paste0("Eligible receptor-bearing cells", suffix))
  save_plot(counts_plot, figure_name("TCR_diversity_eligible_cell_counts"), 18, max(8, length(unique(result$audit$sample_name)) * .3 + 2),
    overwrite = overwrite, fit = FALSE)
  comparison <- plot_full_vs_rarefied(result, suffix = suffix,
    font_size = get0("rarefaction_comparison_font_size", inherits = TRUE, ifnotfound = 14),
    facet_spacing_mm = get0("rarefaction_facet_spacing_mm", inherits = TRUE, ifnotfound = 1.5),
    method_colors = get0("rarefaction_method_colors", inherits = TRUE,
      ifnotfound = c(`Full data` = "#0072B2", Sampling = "#D55E00")))
  save_plot(comparison, figure_name("TCR_diversity_clonality_full_vs_rarefied"), 16, 12,
    overwrite = overwrite, fit = FALSE)
  sampling_boxplot <- plot_rarefied_boxplot(result, suffix = suffix,
    font_size = get0("rarefaction_comparison_font_size", inherits = TRUE, ifnotfound = 14),
    facet_spacing_mm = get0("rarefaction_facet_spacing_mm", inherits = TRUE, ifnotfound = 1.5))
  save_plot(sampling_boxplot, figure_name("TCR_diversity_clonality_rarefied_boxplot"), 16, 9,
    overwrite = overwrite, fit = FALSE)
  baseline_ratios <- normalise_rarefaction_to_baseline(result)
  write.csv(baseline_ratios, file.path(table_dir,
    paste0("tcr_diversity_rarefaction", suffix, "_ratios_to_unexpanded.csv")), row.names = FALSE)
  ratio_plot <- plot_rarefied_baseline_ratio(baseline_ratios, suffix = suffix,
    font_size = get0("rarefaction_comparison_font_size", inherits = TRUE, ifnotfound = 14),
    facet_spacing_mm = get0("rarefaction_facet_spacing_mm", inherits = TRUE, ifnotfound = 1.5))
  save_plot(ratio_plot, figure_name("TCR_diversity_clonality_rarefied_ratio_to_unexpanded"),
    16, 9, overwrite = overwrite, fit = FALSE)
  if (nrow(result$summary)) {
    data <- result$summary[result$summary$metric %in% selected_metrics, , drop = FALSE]
    data$metric <- factor(data$metric, levels = selected_metrics)
    curves <- ggplot2::ggplot(data, ggplot2::aes(sampled_cells, median, group = sample_name, color = group, fill = group)) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), alpha = .08, color = NA) +
      ggplot2::geom_line(linewidth = .5, alpha = .8) + style +
      ggplot2::facet_grid(metric ~ chain, scales = "free", labeller = ggplot2::labeller(metric = label_metrics)) +
      ggplot2::labs(x = "Unique sampled cells", y = NULL, color = "Condition", fill = "Condition",
        title = paste0("Cell-based TCR rarefaction curves", suffix),
        subtitle = "One curve per sample; bands show central 95% of subsampling draws")
    if (exists("color_group", inherits = TRUE)) curves <- curves +
      ggplot2::scale_color_manual(values = get("color_group", inherits = TRUE)) +
      ggplot2::scale_fill_manual(values = get("color_group", inherits = TRUE))
  } else {
    curves <- ggplot2::ggplot() + ggplot2::theme_void() +
      ggplot2::labs(title = paste0("No receptor-bearing cells for rarefaction", suffix))
  }
  save_plot(curves, figure_name("TCR_diversity_rarefaction_curves"), 18, 15, overwrite = overwrite, fit = FALSE)
  invisible(result)
}
