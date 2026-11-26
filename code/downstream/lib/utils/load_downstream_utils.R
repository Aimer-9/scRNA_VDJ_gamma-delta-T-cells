# Load shared settings and individual utility definitions without step analysis.
load_downstream_utils <- function(lib_dir, envir = parent.frame()) {
  lib_dir <- normalizePath(lib_dir, mustWork = TRUE)
  sys.source(file.path(lib_dir, "settings", "plotting.R"), envir = envir)
  sys.source(file.path(lib_dir, "settings", "tcr_feature_policy_v1.R"), envir = envir)
  for (path in sort(list.files(file.path(lib_dir, "utils"), "\\.R$", full.names = TRUE))) {
    sys.source(path, envir = envir)
  }
  invisible(envir)
}
