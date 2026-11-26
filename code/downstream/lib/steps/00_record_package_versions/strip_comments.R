strip_comments <- function(lines) {
  sub("#.*$", "", lines)
}
