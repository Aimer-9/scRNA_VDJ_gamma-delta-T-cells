output_files_exist <- function(paths) {
    all(file.exists(paths) & file.info(paths)$size > 0)
}
