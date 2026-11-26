write_csv_if_missing <- function(data, path, label = "CSV", overwrite = FALSE) {
    if (!overwrite && skip_existing_output(path, label)) {
        return(invisible(FALSE))
    }
    readr::write_csv(data, path)
    invisible(TRUE)
}
