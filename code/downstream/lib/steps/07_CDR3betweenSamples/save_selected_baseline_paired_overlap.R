# Companion view: choose culture comparisons independently for each VDJ lineage.
save_selected_baseline_paired_overlap <- function(data,
    cultures_by_lineage = list(Vd1 = c("AB3", "PAN"), Vd2 = c("ZOL", "PAN")),
    colors = c(Baseline = "#0072B2", Culture = "#E69F00"), overwrite = FALSE) {
  if (!is.list(cultures_by_lineage) || !setequal(names(cultures_by_lineage), c("Vd1", "Vd2")) ||
      anyDuplicated(names(cultures_by_lineage))) stop("Specify selected cultures for Vd1 and Vd2")
  for (lineage in names(cultures_by_lineage)) {
    groups <- cultures_by_lineage[[lineage]]
    if (!length(groups) || anyNA(groups) || any(!nzchar(groups)) || anyDuplicated(groups))
      stop("Selected cultures must be distinct nonempty group names")
    missing <- setdiff(groups, as.character(data$culture[data$lineage == lineage]))
    if (length(missing)) stop("Add selected culture(s) to paired_baseline_cultures: ", paste(missing, collapse = ", "))
  }
  keep <- vapply(seq_len(nrow(data)), function(i)
    as.character(data$culture[i]) %in% cultures_by_lineage[[as.character(data$lineage[i])]], logical(1))
  selected <- data[keep, , drop = FALSE]
  order <- unique(as.character(data$culture))
  order <- order[order %in% selected$culture]
  name <- "Unexpanded_culture_shared_TRD_TRG_pair_dodge_barplot_selected"
  write.csv(selected, file.path(table_dir, paste0(name, ".csv")), row.names = FALSE)
  plot <- plot_baseline_paired_overlap(selected, cultures = order, colors = colors, free_x = TRUE)
  save_plot(plot, name, 14, 7, overwrite = overwrite, fit = FALSE)
  invisible(selected)
}
