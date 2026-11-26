extract_function_packages <- function(lines, fun_name) {
  pattern <- paste0("\\b", fun_name, "\\s*\\(\\s*['\"]?([A-Za-z][A-Za-z0-9._]*)['\"]?")
  matches <- gregexpr(pattern, lines, perl = TRUE)
  found <- unlist(regmatches(lines, matches), use.names = FALSE)
  sub(pattern, "\\1", found, perl = TRUE)
}
