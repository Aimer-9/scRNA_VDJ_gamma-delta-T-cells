save_qc_workflow <- function(stages, output_dir, family = "Arial") {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  stem <- file.path(output_dir, "qc_steps_workflow")
  write.csv(stages, paste0(stem, ".csv"), row.names = FALSE)
  if (!isTRUE(capabilities("cairo"))) stop("Cairo support is required for workflow PDF/PNG export")
  for (format in c("pdf", "svg", "png")) {
    path <- paste0(stem, ".", format)
    if (format == "pdf") grDevices::cairo_pdf(path, width = 8.27, height = 11.69, family = family)
    if (format == "svg") grDevices::svg(path, width = 8.27, height = 11.69, family = family)
    if (format == "png") grDevices::png(path, width = 8.27, height = 11.69, units = "in", res = 300,
      type = "cairo", family = family)
    tryCatch(plot_qc_workflow(stages, family = family), finally = grDevices::dev.off())
    message("[SAVED] ", path)
  }
  invisible(stem)
}
