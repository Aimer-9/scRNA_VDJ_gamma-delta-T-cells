# Shared script setup and data-access helpers used by multiple downstream
# analyses. Keep analysis-specific statistics and plotting in the numbered
# scripts so the workflow remains easy to audit.
read_rds_checked <- function(path, label) {
  if (!file.exists(path)) {
    stop("Missing ", label, ": ", normalizePath(path, mustWork = FALSE), call. = FALSE)
  }
  if (file.info(path)$size == 0) {
    stop("Empty ", label, ": ", normalizePath(path, mustWork = FALSE), call. = FALSE)
  }
  readRDS(path)
}
