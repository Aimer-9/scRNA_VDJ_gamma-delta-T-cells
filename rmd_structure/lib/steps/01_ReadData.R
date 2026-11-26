# Thin runner: editable settings live in 01_ReadData.Rmd; helper functions are in 01_ReadData/.
run_01_ReadData <- function(context, parameters) {
  module <- quote(NULL) # new_step_scope has already loaded this step's definitions.
  analysis <- quote(eval(body(run_analysis), envir = environment()))
  cached_analysis <- quote(eval(body(redraw_saved_outputs), envir = environment()))
  execute_step(context, parameters, module, c("Seurat", "SeuratExtend", "readxl", "tidyverse", "patchwork", "ggpubr", "gplots", "SoupX", "Matrix"), analysis, cached_analysis)
}
