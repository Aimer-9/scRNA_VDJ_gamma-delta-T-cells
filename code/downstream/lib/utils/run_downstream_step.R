# Evaluate in the same scope as the loaded helpers and editable parameters.
# This preserves workflows whose plotting helpers read intermediate analysis data.
run_downstream_step <- function(step, envir = parent.frame()) {
  name <- paste0("run_", step)
  if (!exists(name, envir = envir, inherits = FALSE)) stop("Workflow function ", name, " is not defined; run the numbered step script.")
  runner <- get(name, envir = envir, inherits = FALSE)
  eval(body(runner), envir = envir)
}
