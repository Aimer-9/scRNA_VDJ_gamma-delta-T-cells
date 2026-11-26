extract_namespace_packages <- function(lines) {
  matches <- gregexpr("\\b([A-Za-z][A-Za-z0-9.]*)\\s*:::{0,1}\\s*[A-Za-z.][A-Za-z0-9._]*", lines, perl = TRUE)
  found <- unlist(regmatches(lines, matches), use.names = FALSE)
  sub("\\s*:::{0,1}.*$", "", found, perl = TRUE)
}
