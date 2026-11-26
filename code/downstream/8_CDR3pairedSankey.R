# R version 4.5.2 (2025-10-31)
rm(list = ls())
setwd("/path/to/project")
suppressPackageStartupMessages({
library(tidyverse)
library(ggpubr)
library(RColorBrewer)
library(ggalluvial)
})
options(
  max.print = 100,
  tibble.width = Inf,
  spe = "human"
)

# Load shared utilities and helpers for this step only (no analysis runs here).
downstream_lib_candidates <- c("lib", "code/downstream/lib",
  file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])), "lib"))
downstream_lib_dir <- downstream_lib_candidates[file.exists(file.path(downstream_lib_candidates, "load_step.R"))][1]
if (is.na(downstream_lib_dir)) stop("Cannot find downstream lib/load_step.R; run through scripts/run_downstream.sh or keep lib/ beside the step scripts.")
source(file.path(downstream_lib_dir, "load_step.R"), local = environment())
load_downstream_step("08_CDR3pairedSankey", downstream_lib_dir, envir = environment())

# Editable parameters: review paths, thresholds, marker panels and reuse flags.
# Use the same seed across related steps; the environment can override its default.
downstream_seed <- as.integer(Sys.getenv("TCR_RANDOM_SEED", "1234"))
rds_dir <- "rds"

figure_dir <- file.path("figures", "8_CDR3pairedSankey")

included_annotation_rds <- file.path(rds_dir, "all_annotation_included.rds")

paired_cdr3_rds <- file.path(rds_dir, "barcode_trgd_paired.rds")

top_pair_n_per_sample <- 30

force_cdr3_paired_sankey <- FALSE

force_cdr3_paired_sankey_plot <- TRUE

# Workflow: helpers share the parameters and intermediate data in this step scope.
run_08_CDR3pairedSankey <- function() {
  dir.create(rds_dir, showWarnings = FALSE)

  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  # 1. Read productive VDJ annotations and build paired TRD/TRG CDR3 records.
  all_annotation_included <- readRDS(included_annotation_rds)

  all_annotation_included <- normalise_annotation_levels(all_annotation_included)

  barcode_trgd_paired <- make_paired_cdr3(all_annotation_included)

  paired_cell_fraction <- length(unique(barcode_trgd_paired$barcode)) /
    length(unique(all_annotation_included$barcode))

  barcode_trgd_paired <- add_pair_metadata(barcode_trgd_paired, all_annotation_included)

  save_rds_if_missing(
    barcode_trgd_paired,
    paired_cdr3_rds,
    "paired TRD/TRG CDR3 RDS",
    overwrite = force_cdr3_paired_sankey
  )

  # 2. Plot top TRD/TRG pair sharing within and across groups.
  top_trgd_pair <- summarise_top_pairs(barcode_trgd_paired)

  plot_sankey_trdg_within_group <- plot_pair_sankey_within_group(top_trgd_pair)

  save_plot(plot_sankey_trdg_within_group, "sankey_TRDG_within_group", 18, 16, overwrite = force_cdr3_paired_sankey_plot, fit = FALSE)

  plot_sankey_trdg_among_group <- plot_pair_sankey_among_groups(top_trgd_pair)

  save_plot(plot_sankey_trdg_among_group, "sankey_TRDG_among_group", 16, 9, overwrite = force_cdr3_paired_sankey_plot)
}

# Execute this step with the settings above.
set.seed(downstream_seed)
run_downstream_step("08_CDR3pairedSankey", envir = environment())
