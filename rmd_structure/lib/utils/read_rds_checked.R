# Definitions only. Analysis choices are supplied by the per-step scope.
read_rds_checked <- function(path, label) {
    if (!file.exists(path)) {
        stop("Missing ", label, ": ", normalizePath(path, mustWork = FALSE), call. = FALSE)
    }
    if (file.info(path)$size == 0) {
        stop("Empty ", label, ": ", normalizePath(path, mustWork = FALSE), call. = FALSE)
    }
    readRDS(path)
}
