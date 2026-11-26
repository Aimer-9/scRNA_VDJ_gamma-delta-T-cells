# Thin runner: editable settings live in 03_ClusterFiltering.Rmd; helper functions are in 03_ClusterFiltering/.
run_03_ClusterFiltering <- function(context, parameters) {
  module <- quote(NULL) # new_step_scope has already loaded this step's definitions.
  analysis <- quote(eval(body(run_analysis), envir = environment()))
  cached_analysis <- quote(eval(body(redraw_saved_outputs), envir = environment()))
  execute_step(context, parameters, module, c("Seurat", "SeuratExtend", "genekitr", "gplots", "tidyverse", "patchwork"), analysis, cached_analysis)
}
