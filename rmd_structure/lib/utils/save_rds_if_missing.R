save_rds_if_missing <- function(object, path, label = "RDS", overwrite = FALSE) {
    if (!overwrite && skip_existing_output(path, label)) {
        return(invisible(FALSE))
    }
    saveRDS(object, file = path)
    invisible(TRUE)
}
