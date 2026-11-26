# Bootstrap only: expose library loaders without starting an analysis.
local({
  target <- parent.env(environment())
  for (filename in c("load_downstream_utils.R", "load_downstream_step.R", "run_downstream_step.R")) {
    sys.source(file.path(get("downstream_lib_dir", envir = target), "utils", filename), envir = target)
  }
})
