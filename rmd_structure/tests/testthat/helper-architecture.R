architecture_root <- normalizePath(testthat::test_path("..", ".."))
source(file.path(architecture_root, "lib", "bootstrap.R"))

test_parameters <- function(step, directory = tempfile("rmd-run-")) {
  definition <- step_definitions()[step, ]
  read_rmd_parameters(file.path(architecture_root, paste0(definition$name, ".Rmd")),
    architecture_root, directory)
}

test_step_helpers <- function(step, parameters) {
  definition <- step_definitions()[step, ]
  environment <- new.env(parent = globalenv())
  environment$execute_step <- function(context, parameters, module, packages, analysis, cached_analysis = NULL) {
    scope <- new_step_scope(context, parameters)
    eval(module, scope)
    scope
  }
  sys.source(file.path(architecture_root, "lib", "steps", paste0(definition$name, ".R")), environment)
  context <- make_context(architecture_root, step, parameters)
  environment[[paste0("run_", definition$name)]](context, parameters)
}
