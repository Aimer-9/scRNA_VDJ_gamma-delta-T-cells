# Tests use the same canonical loaders as the numbered scripts and standalone tools.
load_test_downstream_functions <- function(steps = NULL, envir = parent.frame()) {
  lib_dir <- normalizePath(testthat::test_path('..','..','code','downstream','lib'))
  envir$downstream_lib_dir <- lib_dir
  sys.source(file.path(lib_dir, 'load_step.R'), envir = envir)
  if (!length(steps)) {
    envir$load_downstream_utils(lib_dir, envir = envir)
  } else {
    for (step in steps) envir$load_downstream_step(step, lib_dir, envir = envir)
  }
  invisible(envir)
}
