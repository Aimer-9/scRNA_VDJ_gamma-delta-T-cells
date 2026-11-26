json_string <- function(x) {
  paste0("\"", json_escape(x), "\"")
}
