# Reject missing and zero-byte inputs before loading large R packages/objects.
check_file <- function(path, label) {
  if (!file.exists(path) || file.info(path)$size == 0) {
    extra <- ""
    if (grepl("auc_mtx[.]loom$", path)) {
      extra <- paste0(
        "\nRun pySCENIC first, for example:\n",
        "  bash scripts/run_downstream.sh --existing-run <run_id> --step 11 ",
        "--tf-list <TF_LIST> --ranking-db <RANKING_DB> --motif-annotations <MOTIF_ANNOTATIONS>\n",
        "Then rerun step 12."
      )
    }
    stop("Missing or empty ", label, ": ", normalizePath(path, mustWork = FALSE), extra, call. = FALSE)
  }
}
