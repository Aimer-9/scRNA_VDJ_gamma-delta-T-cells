read_script_packages <- function(path) {
  lines <- strip_comments(readLines(path, warn = FALSE))
  packages <- unique(c(
    extract_function_packages(lines, "library"),
    extract_function_packages(lines, "require"),
    extract_namespace_packages(lines)
  ))
  packages <- packages[nzchar(packages)]
  setdiff(packages, c("FALSE", "TRUE", "NULL", "NA"))
}
