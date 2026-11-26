#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
})

# Shared bootstrap resolves helper files without changing command-line behavior.
.pyscenic_script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
downstream_lib_dir <- dirname(normalizePath(.pyscenic_script, mustWork = TRUE))
source(file.path(downstream_lib_dir, "load_step.R"))
load_downstream_step("12_pySCENIC", downstream_lib_dir, envir = environment())
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6) {
  stop(
    "Usage: pyscenic_select_cells.R <seurat_rds> <out_tsv> <group_by> ",
    "<target_cells> <min_cells_per_group> <seed>"
  )
}

seurat_rds <- args[[1]]
out_tsv <- args[[2]]
group_by <- args[[3]]
target_cells <- as.integer(args[[4]])
min_cells_per_group <- as.integer(args[[5]])
seed <- as.integer(args[[6]])

if (is.na(target_cells) || target_cells < 1) {
  stop("target_cells must be a positive integer")
}
if (is.na(min_cells_per_group) || min_cells_per_group < 0) {
  stop("min_cells_per_group must be a non-negative integer")
}
if (is.na(seed)) {
  stop("seed must be an integer")
}

seurat_obj <- readRDS(seurat_rds)
if (!group_by %in% colnames(seurat_obj@meta.data)) {
  stop("Missing metadata column for balanced pySCENIC sampling: ", group_by)
}

metadata <- data.frame(
  cell_id = colnames(seurat_obj),
  group = as.character(seurat_obj@meta.data[[group_by]]),
  stringsAsFactors = FALSE
)
metadata <- metadata[!is.na(metadata$group) & metadata$group != "", , drop = FALSE]
if (nrow(metadata) == 0) {
  stop("No cells with non-empty metadata values in column: ", group_by)
}

target_cells <- min(target_cells, nrow(metadata))
group_sizes <- sort(table(metadata$group), decreasing = TRUE)


allocation <- allocate_cells(group_sizes, target_cells, min_cells_per_group)

set.seed(seed)
selected <- unlist(
  lapply(names(allocation), function(group_name) {
    group_cells <- metadata$cell_id[metadata$group == group_name]
    sample(group_cells, allocation[[group_name]])
  }),
  use.names = FALSE
)

selected_metadata <- metadata[match(selected, metadata$cell_id), , drop = FALSE]
dir.create(dirname(out_tsv), recursive = TRUE, showWarnings = FALSE)
write.table(
  selected_metadata,
  file = out_tsv,
  quote = FALSE,
  sep = "\t",
  row.names = FALSE
)

message("Selected ", nrow(selected_metadata), " cells for pySCENIC from ", nrow(metadata), " available cells.")
message("Balanced by metadata column: ", group_by)
print(table(selected_metadata$group))
