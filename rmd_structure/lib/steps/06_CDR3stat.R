# Thin runner: editable settings live in 06_CDR3stat.Rmd; helper functions are in 06_CDR3stat/.
run_06_CDR3stat <- function(context, parameters) {
  module <- quote(NULL) # new_step_scope has already loaded this step's definitions.
  analysis <- quote(eval(body(run_analysis), envir = environment()))
  execute_step(context, parameters, module, c("Seurat", "SeuratExtend", "tidyverse", "ggseqlogo", "gplots", "ggpubr", "patchwork", "ggalluvial"), analysis)
}
