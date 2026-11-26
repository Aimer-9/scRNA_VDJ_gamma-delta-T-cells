# Read only literal top-level assignments; never execute an analysis script.
read_qc_workflow_setting <- function(path, name) {
  expressions <- parse(path)
  for (expression in expressions) {
    if (!is.call(expression) || !identical(expression[[1]], as.name("<-")) ||
        !identical(expression[[2]], as.name(name))) next
    value <- expression[[3]]
    if (is.atomic(value)) return(value)
    if (is.call(value) && identical(value[[1]], as.name("c"))) {
      items <- as.list(value)[-1]
      if (all(vapply(items, is.atomic, logical(1)))) return(unlist(items, use.names = FALSE))
    }
    stop("Workflow setting must be a literal: ", name, call. = FALSE)
  }
  stop("Cannot find workflow setting ", name, " in ", path, call. = FALSE)
}
