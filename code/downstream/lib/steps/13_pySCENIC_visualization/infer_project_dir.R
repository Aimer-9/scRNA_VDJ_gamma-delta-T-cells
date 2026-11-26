infer_project_dir <- function() {
  command_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  script_path <- sub(file_arg, "", command_args[startsWith(command_args, file_arg)][1])
  if (!is.na(script_path) && nzchar(script_path)) {
    script_path <- normalizePath(script_path, mustWork = FALSE)
    script_dir <- dirname(script_path)
    if (basename(script_dir) == "downstream_scripts") {
      return(dirname(script_dir))
    }
  }
  getwd()
}
