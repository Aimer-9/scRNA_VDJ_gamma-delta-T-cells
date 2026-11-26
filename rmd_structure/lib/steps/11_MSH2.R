# Thin runner: editable settings live in 11_MSH2.Rmd; helper functions are in 11_MSH2/.
run_11_MSH2 <- function(context, parameters) {
  module <- quote(NULL) # new_step_scope has already loaded this step's definitions.
  analysis <- quote(eval(body(run_analysis), envir = environment()))
  execute_step(context, parameters, module, c("Seurat", "SeuratExtend", "tidyverse", "ggpubr", "patchwork", "ComplexHeatmap", "circlize", "grid"), analysis)
}
