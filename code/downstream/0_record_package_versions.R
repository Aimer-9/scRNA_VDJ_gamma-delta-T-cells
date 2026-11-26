# R version 4.5.2 (2025-10-31)
rm(list = ls())

# Load shared utilities and helpers for this step only (no analysis runs here).
downstream_lib_candidates <- c("lib", "code/downstream/lib",
  file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])), "lib"))
downstream_lib_dir <- downstream_lib_candidates[file.exists(file.path(downstream_lib_candidates, "load_step.R"))][1]
if (is.na(downstream_lib_dir)) stop("Cannot find downstream lib/load_step.R; run through scripts/run_downstream.sh or keep lib/ beside the step scripts.")
source(file.path(downstream_lib_dir, "load_step.R"), local = environment())
load_downstream_step("00_record_package_versions", downstream_lib_dir, envir = environment())

# Editable parameters: review paths, thresholds, marker panels and reuse flags.
# Use the same seed across related steps; the environment can override its default.
downstream_seed <- as.integer(Sys.getenv("TCR_RANDOM_SEED", "1234"))
project_dir <- "/path/to/project"

code_dir <- file.path("code", "downstream")

output_path <- "renv.lock"

script_name <- "0_record_package_versions.R"

# Workflow: helpers share the parameters and intermediate data in this step scope.
run_00_record_package_versions <- function() {
  if (dir.exists(project_dir)) {
    setwd(project_dir)
  }

  script_paths <- list.files(
    code_dir,
    pattern = "\\.[Rr]$",
    full.names = TRUE,
    recursive = TRUE
  )

  script_paths <- script_paths[basename(script_paths) != script_name]

  used_packages <- unique(unlist(lapply(script_paths, read_script_packages), use.names = FALSE))

  used_packages <- sort(used_packages[nzchar(used_packages)])

  installed_packages <- utils::installed.packages()

  installed_used_packages <- intersect(used_packages, rownames(installed_packages))

  missing_packages <- setdiff(used_packages, rownames(installed_packages))

  package_records <- vapply(
    installed_used_packages,
    write_package_record,
    character(1),
    installed_packages = installed_packages
  )

  lockfile <- c(
    "{",
    "  \"R\": {",
    paste0("    \"Version\": ", json_string(getRversion())),
    "  },",
    "  \"Packages\": {",
    paste(package_records, collapse = ",\n"),
    "  }",
    "}"
  )

  writeLines(lockfile, output_path)

  message("Wrote renv-style package version lockfile: ", normalizePath(output_path, mustWork = FALSE))

  if (length(missing_packages) > 0) {
    message("Packages used by scripts but not installed here: ", paste(missing_packages, collapse = ", "))
  }
}

# Execute this step with the settings above.
set.seed(downstream_seed)
run_downstream_step("00_record_package_versions", envir = environment())
