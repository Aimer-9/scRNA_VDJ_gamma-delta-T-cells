# Thin runner: editable settings live in 02_DataClean.Rmd; helper functions are in 02_DataClean/.
run_02_DataClean <- function(context, parameters) {
  module <- quote(NULL) # new_step_scope has already loaded this step's definitions.
  analysis <- quote(eval(body(run_analysis), envir = environment()))
  execute_step(context, parameters, module, c("Seurat", "SeuratExtend", "scDblFinder", "readxl", "tidyverse", "patchwork", "ggpubr", "gplots"), analysis)
}
