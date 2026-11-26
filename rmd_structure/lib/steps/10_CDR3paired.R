# Thin runner: editable settings live in 10_CDR3paired.Rmd; helper functions are in 10_CDR3paired/.
run_10_CDR3paired <- function(context, parameters) {
  module <- quote(NULL) # new_step_scope has already loaded this step's definitions.
  analysis <- quote(eval(body(run_analysis), envir = environment()))
  execute_step(context, parameters, module, c("Seurat", "SeuratExtend", "clusterProfiler", "tidyverse", "gplots", "ggpubr", "patchwork", "RColorBrewer", "ggsci", "monocle3", "SeuratWrappers", "ComplexHeatmap", "circlize", "msigdbr", "grid"), analysis)
}
