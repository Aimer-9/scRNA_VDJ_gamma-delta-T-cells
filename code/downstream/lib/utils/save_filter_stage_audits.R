# Each pie answers: which samples contributed the cells removed at THIS stage?
# This denominator differs from a sample's removal rate and original retention.
save_filter_stage_audits <- function(stats, table_dir, save_plot,
    sample_colors = get0("color_sample_name", inherits = TRUE, ifnotfound = character())) {
  required <- c("stage_order", "filter_name", "rule", "sample_id", "sample_name",
    "before_cells", "after_cells", "filtered_cells")
  if (!all(required %in% names(stats))) stop("Incomplete stage filtering statistics")
  keys <- unique(stats[c("stage_order", "filter_name")])
  keys <- keys[order(keys$stage_order), , drop = FALSE]
  samples <- unique(stats$sample_id)
  # Match display names to the shared palette, then key colors by raw sample ID.
  # Stable grey handles unconfigured/excluded samples without shifting other colors.
  sample_names <- as.character(stats$sample_name[match(samples, stats$sample_id)])
  sample_names <- sub("^Naive_", "Unexpanded_", sample_names)
  mapped_colors <- unname(sample_colors[sample_names])
  mapped_colors[is.na(mapped_colors)] <- "#BDBDBD"
  colors <- stats::setNames(mapped_colors, samples)
  summaries <- lapply(seq_len(nrow(keys)), function(i) {
    stage <- stats[stats$stage_order == keys$stage_order[i] &
      stats$filter_name == keys$filter_name[i], , drop = FALSE]
    if (anyDuplicated(stage$sample_id) || anyNA(stage$filtered_cells) ||
        any(stage$filtered_cells < 0) || any(stage$before_cells - stage$after_cells != stage$filtered_cells))
      stop("Inconsistent per-sample counts for filter ", keys$filter_name[i])
    before <- sum(stage$before_cells)
    after <- sum(stage$after_cells)
    removed <- sum(stage$filtered_cells)
    stage$stage_total_before_cells <- before
    stage$stage_total_after_cells <- after
    stage$stage_total_removed_cells <- removed
    stage$percent_of_stage_removed_cells <- if (removed > 0) 100 * stage$filtered_cells / removed else NA_real_
    stage$pie_percentage_denominator <- "All cells removed at this stage, across samples"
    # Report the rate within each sample separately from its share of the pie.
    # New runs provide the original step-1 baseline; label older CSV fallbacks.
    has_original <- "original_cells" %in% names(stage)
    stage$sample_total_cells <- if (has_original) stage$original_cells else stage$before_cells
    if (anyNA(stage$sample_total_cells) || any(!is.finite(stage$sample_total_cells)) ||
        any(stage$sample_total_cells < stage$before_cells))
      stop("Invalid sample denominator for filter ", keys$filter_name[i])
    stage$percent_removed_of_sample_total <- ifelse(stage$sample_total_cells > 0,
      100 * stage$filtered_cells / stage$sample_total_cells, NA_real_)
    stage$sample_removal_percentage_denominator <- if (has_original)
      "Original step-1 GEX cells before sample exclusion" else "Sample input cells at this stage (original baseline unavailable)"
    stage$percent_removed_from_stage_input <- ifelse(stage$before_cells > 0,
      100 * stage$filtered_cells / stage$before_cells, NA_real_)
    basename <- sprintf("filter_stage_%02d_%s_removed_by_sample", keys$stage_order[i],
      gsub("[^A-Za-z0-9_-]", "_", keys$filter_name[i]))
    write.csv(stage, file.path(table_dir, paste0(basename, ".csv")), row.names = FALSE)
    title <- paste0("Stage ", keys$stage_order[i], ": ", keys$filter_name[i])
    subtitle <- sprintf("Input: %s | Retained: %s | Removed: %s (%s of stage input)",
      format(before, big.mark = ",", trim = TRUE), format(after, big.mark = ",", trim = TRUE),
      format(removed, big.mark = ",", trim = TRUE),
      if (before > 0) sprintf("%.1f%%", 100 * removed / before) else "NA")
    if (removed > 0) {
      pie <- stage[stage$filtered_cells > 0, , drop = FALSE]
      pie$sample_id <- factor(pie$sample_id, levels = samples)
      labels <- stats::setNames(sprintf("%s: %s cells\n%.1f%% of removed; %.1f%% of sample total", pie$sample_name,
        format(pie$filtered_cells, big.mark = ",", trim = TRUE), pie$percent_of_stage_removed_cells,
        pie$percent_removed_of_sample_total), as.character(pie$sample_id))
      pie$label <- ifelse(pie$percent_of_stage_removed_cells >= 12 & nrow(pie) <= 10,
        sprintf("%s cells\n%.1f%% of removed\n%.1f%% of sample", format(pie$filtered_cells, big.mark = ",", trim = TRUE),
          pie$percent_of_stage_removed_cells, pie$percent_removed_of_sample_total), "")
      plot <- ggplot2::ggplot(pie, ggplot2::aes(x = "", y = filtered_cells, fill = sample_id)) +
        ggplot2::geom_col(width = 1, colour = "white") +
        ggplot2::geom_text(ggplot2::aes(label = label), position = ggplot2::position_stack(vjust = 0.5),
          size = 4.23) + ggplot2::coord_polar(theta = "y") +
        ggplot2::scale_fill_manual(values = colors, breaks = as.character(pie$sample_id), labels = labels) +
        ggplot2::labs(fill = "Removed cells and sample removal rate")
    } else {
      # A zero-removal stage has no pie denominator; do not invent a 100% slice.
      plot <- ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0,
        label = "No cells removed at this stage", size = 5)
    }
    plot <- plot + ggplot2::theme_void(base_size = 12) +
      ggplot2::labs(title = title, subtitle = subtitle,
        caption = paste0("Pie: share of all cells removed at this stage. Sample total: ",
          if (has_original) "original step-1 GEX cells before sample exclusion." else "sample input cells at this stage (original baseline unavailable).")) +
      ggplot2::theme(legend.position = "right",
        plot.background = ggplot2::element_rect(fill = "white", colour = NA),
        legend.background = ggplot2::element_rect(fill = "white", colour = NA),
        plot.margin = ggplot2::margin(12, 12, 12, 12))
    save_plot(plot, basename, 16, max(7, sum(stage$filtered_cells > 0) * 0.55 + 2),
      overwrite = TRUE, fit = FALSE)
    data.frame(stage_order = keys$stage_order[i], filter_name = keys$filter_name[i],
      rule = paste(unique(stage$rule), collapse = "; "), before_cells = before,
      after_cells = after, filtered_cells = removed,
      percent_removed_from_stage_input = if (before > 0) 100 * removed / before else NA_real_)
  })
  summary <- dplyr::bind_rows(summaries)
  invisible(summary)
}
