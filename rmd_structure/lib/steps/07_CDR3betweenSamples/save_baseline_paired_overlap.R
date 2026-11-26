save_baseline_paired_overlap <- function(annotation, metadata, baseline = "Unexpanded",
    cultures = c("Blank", "AB3", "ZOL", "PAN", "MSH2"), colors = c(Baseline = "#0072B2", Culture = "#E69F00"), overwrite = FALSE) {
  if (!"v_gene" %in% names(annotation)) stop("Baseline lineage sharing requires VDJ v_gene calls")
  prepared <- prepare_paired_clonotypes(annotation, metadata)
  data <- summarise_baseline_paired_overlap(prepared, baseline, cultures)
  name <- "Unexpanded_culture_shared_TRD_TRG_pair_dodge_barplot"
  write.csv(data, file.path(table_dir, paste0(name, ".csv")), row.names = FALSE)
  save_plot(plot_baseline_paired_overlap(data, cultures, colors), name, 14, if (length(cultures) > 3) 11 else 7,
    overwrite = overwrite, fit = FALSE)
  invisible(data)
}
