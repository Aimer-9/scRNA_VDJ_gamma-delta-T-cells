save_unexpanded_lineage_diversity <- function(annotation, metadata,
    seed = 1234L, repeats = 100L, min_cells = 200L, depths = NULL, overwrite = FALSE) {
  result <- compare_unexpanded_lineage_diversity(annotation, metadata,
    seed = seed, repeats = repeats, min_cells = min_cells, depths = depths)
  prefix <- "Unexpanded_Vd1_Vd2_CDR3_diversity"
  for (name in names(result)) write.csv(result[[name]], file.path(table_dir, paste0(prefix, "_", name, ".csv")), row.names = FALSE)
  plot <- plot_unexpanded_lineage_diversity(result,
    font_size = get0("rarefaction_comparison_font_size", inherits = TRUE, ifnotfound = 14))
  save_plot(plot, prefix, 16, 9, overwrite = overwrite, fit = FALSE)
  invisible(result)
}
