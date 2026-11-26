skip_existing_output <- function(paths, label) {
    if (output_files_exist(paths)) {
        message("[SKIP] Existing ", label, ": ", paste(paths, collapse = ", "))
        return(TRUE)
    }
    FALSE
}
