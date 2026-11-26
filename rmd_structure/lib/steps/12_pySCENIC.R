run_12_pySCENIC <- function(context, parameters) {
  if (!isTRUE(parameters$execute_analysis)) return(collect_step_result(context, parameters, reused = TRUE))
  if (nonempty_files(parameters$checkpoint_outputs) && !parameters$rebuild_data) {
    message("Reusing existing pySCENIC outputs. Set rebuild_data = TRUE to rerun inference.")
    return(collect_step_result(context, parameters, reused = TRUE))
  }
  validate_step_inputs(context, parameters)
  prepare_run_directories(context)
  script <- file.path(context$root, "lib", "pyscenic", "run.sh")
  args <- c(script, "--project-dir", context$run_dir, "--seurat-rds", parameters$seurat_rds,
    "--out-dir", parameters$out_dir, "--tf-list", parameters$tf_list,
    "--motif-annotations", parameters$motif_annotations, "--assay", parameters$assay,
    "--layer", parameters$layer, "--target-cells", parameters$target_cells,
    "--group-by", parameters$group_by, "--min-cells-per-group", parameters$min_cells_per_group,
    "--min-counts-per-gene", parameters$min_counts_per_gene, "--min-cells-per-gene", parameters$min_cells_per_gene,
    "--export-chunk-cells", parameters$export_chunk_cells, "--loom-chunk-cells", parameters$loom_chunk_cells,
    "--num-workers", parameters$num_workers, "--grn-num-workers", parameters$grn_num_workers,
    "--grn-method", parameters$grn_method, "--ctx-mode", parameters$ctx_mode, "--seed", parameters$seed,
    "--pyscenic-python", parameters$pyscenic_python, "--pyscenic-command", parameters$pyscenic_command)
  for (path in parameters$ranking_dbs) args <- c(args, "--ranking-db", path)
  if (parameters$rebuild_data) args <- c(args, "--force-selection", "--force-export")
  previous <- Sys.getenv("TCR_RANDOM_SEED", unset = NA_character_)
  on.exit(if (is.na(previous)) Sys.unsetenv("TCR_RANDOM_SEED") else Sys.setenv(TCR_RANDOM_SEED = previous), add = TRUE)
  Sys.setenv(TCR_RANDOM_SEED = parameters$seed)
  status <- system2("bash", shQuote(as.character(args)))
  if (status != 0L) stop("pySCENIC failed with exit status ", status)
  collect_step_result(context, parameters)
}
