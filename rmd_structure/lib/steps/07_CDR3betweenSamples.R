# Thin runner: editable settings live in 07_CDR3betweenSamples.Rmd; helper functions are in 07_CDR3betweenSamples/.
run_07_CDR3betweenSamples <- function(context, parameters) {
  module <- quote(NULL) # new_step_scope has already loaded this step's definitions.
  analysis <- quote(eval(body(run_analysis), envir = environment()))
  execute_step(context, parameters, module, c("Seurat", "SeuratExtend", "tidyverse", "gplots", "ggpubr", "patchwork", "circlize", "ComplexHeatmap", "grid"), analysis)
}
