read_optional_rds <- function(path, label) {
    if (!file.exists(path) || file.info(path)$size == 0) {
        message("[SKIP] Missing optional ", label, ": ", normalizePath(path, mustWork = FALSE))
        return(NULL)
    }
    readRDS(path)
}
