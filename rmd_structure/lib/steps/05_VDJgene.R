# Thin runner: editable settings live in 05_VDJgene.Rmd; helper functions are in 05_VDJgene/.
run_05_VDJgene <- function(context, parameters) {
  module <- quote(NULL) # new_step_scope has already loaded this step's definitions.
  analysis <- quote(eval(body(run_analysis), envir = environment()))
  execute_step(context, parameters, module, c("Seurat", "SeuratExtend", "gplots", "tidyverse", "patchwork", "ggpubr"), analysis)
}
