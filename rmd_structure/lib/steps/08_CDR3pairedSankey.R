# Thin runner: editable settings live in 08_CDR3pairedSankey.Rmd; helper functions are in 08_CDR3pairedSankey/.
run_08_CDR3pairedSankey <- function(context, parameters) {
  module <- quote(NULL) # new_step_scope has already loaded this step's definitions.
  analysis <- quote(eval(body(run_analysis), envir = environment()))
  execute_step(context, parameters, module, c("tidyverse", "ggpubr", "RColorBrewer", "ggalluvial"), analysis)
}
