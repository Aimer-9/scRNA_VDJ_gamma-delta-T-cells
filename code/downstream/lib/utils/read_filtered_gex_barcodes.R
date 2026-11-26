# Avoid mixing newly counted Cell Ranger cells with preserved older RDS files.
read_filtered_gex_barcodes <- function(filtered_dir) {
  path <- file.path(filtered_dir, "barcodes.tsv.gz")
  if (!file.exists(path)) path <- file.path(filtered_dir, "barcodes.tsv")
  if (!file.exists(path)) stop("Missing filtered GEX barcode file: ", filtered_dir, call. = FALSE)
  connection <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(connection))
  barcodes <- readLines(connection, warn = FALSE)
  if (!length(barcodes) || anyNA(barcodes) || any(!nzchar(barcodes)) || anyDuplicated(barcodes)) {
    stop("Filtered GEX barcodes must be nonempty and unique: ", path, call. = FALSE)
  }
  barcodes
}
