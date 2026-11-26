# Load shared utilities plus functions belonging to one numbered analysis step.
# Source definitions in the caller's scope; parameters remain editable in its script.
load_downstream_step <- function(step, lib_dir, envir = parent.frame()) {
  lib_dir <- normalizePath(lib_dir, mustWork = TRUE)
  step_dir <- file.path(lib_dir, "steps", step)
  if (!dir.exists(step_dir)) stop("Unknown downstream analysis step: ", step)
  load_downstream_utils(lib_dir, envir = envir)
  for (path in sort(list.files(step_dir, "\\.R$", full.names = TRUE))) {
    sys.source(path, envir = envir)
  }
  invisible(envir)
}
