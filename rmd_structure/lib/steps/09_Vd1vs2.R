# Thin runner: editable settings live in 09_Vd1vs2.Rmd; helper functions are in 09_Vd1vs2/.
run_09_Vd1vs2 <- function(context, parameters) {
  module <- quote(NULL) # new_step_scope has already loaded this step's definitions.
  analysis <- quote(eval(body(run_analysis), envir = environment()))
  execute_step(context, parameters, module, c("Seurat", "SeuratExtend", "tidyverse", "ggpubr", "patchwork", "circlize", "ComplexHeatmap", "grid"), analysis)
}
