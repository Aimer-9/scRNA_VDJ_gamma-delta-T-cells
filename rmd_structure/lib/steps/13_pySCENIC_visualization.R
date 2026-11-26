# Thin runner: editable settings live in 13_pySCENIC_visualization.Rmd; helper functions are in 13_pySCENIC_visualization/.
run_13_pySCENIC_visualization <- function(context, parameters) {
  module <- quote(NULL) # new_step_scope has already loaded this step's definitions.
  analysis <- quote(eval(body(run_analysis), envir = environment()))
  execute_step(context, parameters, module, c("hdf5r", "Seurat", "Matrix", "dplyr", "tidyr", "readr", "ggplot2", "patchwork", "ComplexHeatmap", "circlize", "grid"), analysis)
}
