# Definitions only. Analysis choices are supplied by the per-step scope.
read_original_sample_counts <- function(table_dir = "table") {
    path <- file.path(table_dir, "1_ReadData_pre_exclusion_samples.csv")
    if (!file.exists(path))
        stop("Missing original sample counts: ", path, ". Run step 1 first.", call. = FALSE)
    data <- read.csv(path, stringsAsFactors = FALSE)
    required <- c("sample_id", "sample_name", "pre_exclusion_gex_cells")
    if (!all(required %in% names(data)))
        stop("Invalid original sample-count table: ", path)
    data.frame(sample_id = data$sample_id, sample_name = data$sample_name, original_cells = data$pre_exclusion_gex_cells,
        stringsAsFactors = FALSE)
}
