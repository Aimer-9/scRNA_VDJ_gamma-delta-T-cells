# R version 4.5.2 (2025-10-31)
# Step 1: read Cell Ranger GEX/VDJ data, preserve original sample counts,
# apply configured sample exclusions, correct ambient RNA with SoupX, and
# build the pre-filter Seurat checkpoint consumed by step 2.
# Productive-contig selection applies to VDJ annotations here. GEX cells with
# no productive TRD/TRG contigs remain in the Seurat object until step 2.
rm(list = ls())
setwd("/path/to/project")
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratExtend)
  library(readxl)
  library(tidyverse)
  library(patchwork)
  library(ggpubr)
  library(gplots)
  library(SoupX)
  library(Matrix)
})
options(
  tibble.width = Inf,
  print.width = Inf,
  max.print = 200
)

# Load shared utilities and helpers for this step only (no analysis runs here).
downstream_lib_candidates <- c("lib", "code/downstream/lib",
  file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])), "lib"))
downstream_lib_dir <- downstream_lib_candidates[file.exists(file.path(downstream_lib_candidates, "load_step.R"))][1]
if (is.na(downstream_lib_dir)) stop("Cannot find downstream lib/load_step.R; run through scripts/run_downstream.sh or keep lib/ beside the step scripts.")
source(file.path(downstream_lib_dir, "load_step.R"), local = environment())
load_downstream_step("01_ReadData", downstream_lib_dir, envir = environment())

# Editable parameters: review paths, thresholds, marker panels and reuse flags.
# Use the same seed across related steps; the environment can override its default.
downstream_seed <- as.integer(Sys.getenv("TCR_RANDOM_SEED", "1234"))
# Inputs: one Cell Ranger multi directory per raw sample_id, plus sample
# metadata with sample_id, group, and timepoint. Raw IDs are used for joins;
# display names are constructed as group_timepoint (e.g. Unexpanded_4).
cellranger_dir <- "/path/to/cellranger/output"

metadata_file <- "config/samples.csv"

rds_dir <- "rds"

figure_dir <- file.path("figures", "1_ReadData")

soupx_dir <- "soupx"

table_dir <- "table"

# These CSVs retain every configured sample, including excluded Blank-2.
# Original filtered-GEX cell counts supply cumulative-retention denominators
# for later filtering stages; contig summaries also retain nonproductive calls.
pre_exclusion_sample_csv <- file.path(table_dir, "1_ReadData_pre_exclusion_samples.csv")

pre_exclusion_contig_csv <- file.path(table_dir, "1_ReadData_pre_exclusion_contigs.csv")

sample_exclusions_csv <- file.path(table_dir, "1_ReadData_sample_exclusions.csv")

filter_stats_file <- file.path(table_dir, "1_ReadData_filter_stats_by_sample.csv")

# Step-2 inputs: productive contig rows, productive chain counts/V-gene flags,
# and all included filtered-GEX cells with SoupX-adjusted RNA counts.
vdj_annotation_filtered_rds <- file.path(rds_dir, "All_VDJ_annotation_filtered.rds")

vdj_annotation_stat_rds <- file.path(rds_dir, "VDJ_annotation_stat.rds")

seurat_before_filtering_rds <- file.path(rds_dir, "all_seurat_before_filtering.rds")

# Explicit historical exclusion, not an automatic <1000-cell filtering rule.
# Blank-2 is summarized before exclusion; other samples are not removed just
# because their cell counts fall below that historical value.
excluded_sample_id <- c("Blank-2")

# Per-barcode flags indicate whether any annotation contains these V genes.
v_gene_columns <- c(
  "Vδ1" = "TRDV1",
  "Vδ2" = "TRDV2",
  "Vδ3" = "TRDV3",
  "Vγ2" = "TRGV2",
  "Vγ3" = "TRGV3",
  "Vγ4" = "TRGV4",
  "Vγ5" = "TRGV5",
  "Vγ8" = "TRGV8",
  "Vγ9" = "TRGV9"
)

# These settings apply to the temporary Seurat clustering used by SoupX.
# min_cells_per_gene filters genes for this clustering, not final GEX cells.
min_cells_per_gene <- 3

soupx_cluster_dims <- 1:20

soupx_cluster_resolution <- 0.5

# TRUE permits replacing VDJ/Seurat RDS checkpoints. FALSE preserves existing
# RDS files even when the script executes again to regenerate figures/tables.
force_read_data <- FALSE

# Rebuilding RDS files does not require repeating compatible SoupX correction.
# Enable separately only when the correction itself needs to be recomputed.
force_soupx <- FALSE

# TRUE redraws plots and executes the script body; it is not a shortcut that
# only reads the final Seurat RDS. Use force_read_data=TRUE as well when the
# saved checkpoints must reflect changed inputs/settings or new correction.
force_read_data_plot <- TRUE

# Workflow: helpers share the parameters and intermediate data in this step scope.
run_01_ReadData <- function() {
  dir(cellranger_dir)

  dir.create(rds_dir, showWarnings = FALSE)

  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  dir.create(soupx_dir, showWarnings = FALSE)

  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

  # Skip only when the listed checkpoints/tables exist and both execution flags
  # are FALSE. SoupX cache reuse is checked separately for each sample below.
  if (output_files_exist(c(
    vdj_annotation_filtered_rds, vdj_annotation_stat_rds, seurat_before_filtering_rds,
    pre_exclusion_sample_csv, pre_exclusion_contig_csv, sample_exclusions_csv, filter_stats_file
  )) && !force_read_data && !force_read_data_plot) {
    message("[SKIP] Existing 1_ReadData checkpoint RDS files: ", paste(
      c(vdj_annotation_filtered_rds, vdj_annotation_stat_rds, seurat_before_filtering_rds),
      collapse = ", "
    ))
    if (file.exists(filter_stats_file))
      write_filter_stats(read.csv(filter_stats_file, stringsAsFactors = FALSE), filter_stats_file,
        save_plot = save_plot)
    quit(save = "no")
  } else if (output_files_exist(c(vdj_annotation_filtered_rds, vdj_annotation_stat_rds, seurat_before_filtering_rds)) && force_read_data) {
    message("[FORCE] Rebuilding 1_ReadData outputs from current script settings.")
  } else if (output_files_exist(c(vdj_annotation_filtered_rds, vdj_annotation_stat_rds, seurat_before_filtering_rds)) && force_read_data_plot) {
    message("[PLOT] Re-drawing 1_ReadData figures without forcing checkpoint RDS overwrites.")
  }

  # 1. Resolve raw droplets, sample-filtered GEX cells, and gamma/delta contigs.
  # Cell Ranger output directories are named directly by sample ID (for example,
  # `Ab3-2` or `ZOL-7`); non-sample entries are removed after matching metadata.
  sample_list <- dir(cellranger_dir)

  # exp file paths
  raw_matrix_filepath <-
    paste0(
      cellranger_dir, "/",
      sample_list,
      "/outs/multi/count/raw_feature_bc_matrix/"
    )

  filtered_matrix_filepath <-
    paste0(
      cellranger_dir, "/",
      sample_list,
      "/outs/per_sample_outs/",
      sample_list, "/count/sample_filtered_feature_bc_matrix/"
    )

  # vdj annotation file paths
  data_annotation_filepath <-
    paste0(
      cellranger_dir, "/",
      sample_list,
      "/outs/multi/vdj_t_gd/all_contig_annotations.csv"
    )

  # Normalize historical Naive group labels to Unexpanded for display, keeping
  # raw sample IDs such as naive-4 unchanged for paths and joins.
  meta <- read.csv(metadata_file)

  meta$group <-
    factor(normalise_group_values(meta$group),
      levels = group_levels
    )

  meta$sample_name <- paste0(meta$group, "_", meta$timepoint)

  validate_join_key(meta, "sample_id", "Sample metadata", require_unique = TRUE)

  # 2. Audit every configured sample before removing any sample. Recovery in
  # the pre-exclusion table uses original filtered-GEX cells, not VDJ barcodes.
  pre_exclusion_summaries <- vector("list", nrow(meta))

  included_annotations <- list()

  for (i in seq_len(nrow(meta))) {
    sample_id <- meta$sample_id[i]
    sample_index <- match(sample_id, sample_list)
    if (is.na(sample_index)) stop("Missing Cell Ranger output for configured sample: ", sample_id)
    gex_barcodes <- read_filtered_gex_barcodes(filtered_matrix_filepath[sample_index])
    annotation <- read_vdj_annotation(data_annotation_filepath[sample_index], sample_id)
    excluded <- sample_id %in% excluded_sample_id
    reason <- if (!excluded) {
      ""
    } else if (sample_id == "Blank-2") {
      "Configured exclusion: Blank-2 (historically reported fewer than 1000 cells)"
    } else {
      "Explicitly listed in excluded_sample_id"
    }
    pre_exclusion_summaries[[i]] <- summarise_pre_exclusion_sample(
      annotation, gex_barcodes, sample_id, meta$sample_name[i], as.character(meta$group[i]), excluded, reason
    )
    if (!excluded) included_annotations[[sample_id]] <- annotation
  }

  pre_exclusion_samples <- bind_rows(lapply(pre_exclusion_summaries, `[[`, "samples"))

  pre_exclusion_contigs <- bind_rows(lapply(pre_exclusion_summaries, `[[`, "contigs"))

  # Do not replace changed original counts while retaining old RDS checkpoints.
  # If counts/exclusions changed, explicitly rebuild the matching step-1 RDS files.
  check_step1_baseline_replacement(
    pre_exclusion_samples, pre_exclusion_sample_csv,
    c(vdj_annotation_filtered_rds, vdj_annotation_stat_rds, seurat_before_filtering_rds), force_read_data
  )

  write.csv(pre_exclusion_samples, pre_exclusion_sample_csv, row.names = FALSE)

  write.csv(pre_exclusion_contigs, pre_exclusion_contig_csv, row.names = FALSE)

  write.csv(pre_exclusion_samples %>% filter(excluded), sample_exclusions_csv, row.names = FALSE)

  original_sample_counts <- pre_exclusion_samples %>%
    transmute(sample_id, sample_name, original_cells = pre_exclusion_gex_cells)

  sample_filter_stats <- pre_exclusion_samples %>% transmute(
    filter_name = "initial_sample_exclusion", sample_id, sample_name,
    threshold = paste0("sample_id not in {", paste(excluded_sample_id, collapse = ","), "}"),
    before_cells = pre_exclusion_gex_cells,
    filtered_cells = cells_removed_by_sample_exclusion,
    after_cells = post_sample_exclusion_gex_cells,
    percent_filtered = percent_removed_by_sample_exclusion,
    exclusion_reason
  )

  write_filter_stats(
    annotate_filter_stats(sample_filter_stats, original_sample_counts, stage_order = 1L),
    filter_stats_file, save_plot = save_plot
  )

  rm(pre_exclusion_summaries, annotation, gex_barcodes)

  # Apply configured exclusions only after their counts and reasons are recorded.
  meta <- meta %>%
    filter(!sample_id %in% excluded_sample_id)

  meta$sample_name <- factor(meta$sample_name, levels = sample_name_levels)

  keep_samples <- sample_list %in% meta$sample_id

  sample_list <- sample_list[keep_samples]

  raw_matrix_filepath <- raw_matrix_filepath[keep_samples]

  filtered_matrix_filepath <- filtered_matrix_filepath[keep_samples]

  data_annotation_filepath <- data_annotation_filepath[keep_samples]

  # 3. Join included VDJ annotations to metadata, then prepare productive calls.
  all_annotation <- bind_rows(included_annotations[sample_list])

  rm(included_annotations)

  # Join VDJ annotations to metadata. Explicit key validation avoids the opaque
  # base::merge() `fix.by` error when an input schema has changed.
  # sample is the name in raw data when sequencing
  # sample_name is the proper sample name, with group info and batch info
  # e.g. AB3_2 means group AB3, batch 2
  validate_join_key(all_annotation, "sample", "VDJ annotations")

  validate_join_key(meta, "sample_id", "Sample metadata", require_unique = TRUE)

  all_annotation <- all_annotation %>%
    inner_join(meta, by = c("sample" = "sample_id"))

  if (nrow(all_annotation) == 0) {
    stop("No VDJ annotation samples matched `sample_id` in metadata. Check Cell Ranger sample names and config/samples.csv.", call. = FALSE)
  }

  # stat Vδ and Vγ gene usage, create new columns for each V gene of interest
  # because one cell can have multiple contigs, we need to group by barcode
  # and check if the V gene of interest is present in any of the contigs
  all_annotation <- add_v_gene_flags(all_annotation)

  # Group and sample productivity figures are exported after the GEX join so
  # productive-cell percentages include GEX cells without VDJ calls.


  # Keep productive VDJ rows only; do not remove GEX cells at this point.
  all_annotation_filter <- all_annotation %>%
    filter(productive == "true")

  # trd/trg count productive contig rows per barcode, not unique CDR3 clonotypes.
  annotation_stat <-
    all_annotation_filter %>%
    group_by(barcode) %>%
    summarise(trd = sum(chain == "TRD"), trg = sum(chain == "TRG"))

  annotation_gene_flags <- all_annotation_filter[, c(
    "barcode", "Vd1", "Vd2", "Vd3",
    "Vg2", "Vg3", "Vg4", "Vg5", "Vg8", "Vg9"
  )] %>%
    distinct()

  validate_join_key(annotation_stat, "barcode", "VDJ chain-count summary", require_unique = TRUE)

  validate_join_key(annotation_gene_flags, "barcode", "VDJ gene flags", require_unique = TRUE)

  annotation_stat <- annotation_stat %>%
    inner_join(annotation_gene_flags, by = "barcode")

  # save filtered annotation data and stat data
  save_rds_if_missing(all_annotation_filter, vdj_annotation_filtered_rds, "filtered VDJ annotation RDS", overwrite = force_read_data)

  save_rds_if_missing(annotation_stat, vdj_annotation_stat_rds, "VDJ annotation stat RDS", overwrite = force_read_data)

  # 4. Correct each included sample and merge once with sample-ID prefixes.
  # A single merge keeps RNA layer names tied to samples rather than repeatedly
  # nesting names through successive pairwise merges.
  all_seurat_list <-
    lapply(seq_along(sample_list), function(i) {
      message("Running SoupX and reading 10x data for sample: ", sample_list[i])
      soupx_result <- run_soupx(
        sample_id = sample_list[i],
        raw_dir = raw_matrix_filepath[i],
        filtered_dir = filtered_matrix_filepath[i],
        out_dir = soupx_dir
      )
      tmp_count <- soupx_result$adjusted_counts
      tmp_se <- CreateSeuratObject(
        tmp_count,
        assay = "RNA",
        names.field = 1,
        names.delim = "_",
        meta.data = NULL,
        project = sample_list[i]
      )
      tmp_se$soupx_contamination <- soupx_result$contamination_metadata[colnames(tmp_se), "rho"]
      tmp_se$soupx_umis <- soupx_result$contamination_metadata[colnames(tmp_se), "nUMIs"]
      tmp_se
    })

  all_seurat <- merge_seurat_samples(all_seurat_list, sample_list)

  rm(all_seurat_list)

  gc()

  # 5. Attach display metadata by raw sample ID and receptor counts by barcode.
  sample_meta <- meta[match(all_seurat$orig.ident, meta$sample_id), ]

  if (any(is.na(sample_meta$sample_id))) {
    missing_samples <- unique(all_seurat$orig.ident[is.na(sample_meta$sample_id)])
    stop("Missing sample metadata for: ", paste(missing_samples, collapse = ", "))
  }

  all_seurat$sample_name <- sample_meta$sample_name

  all_seurat$group <- sample_meta$group

  all_seurat$group <-
    factor(all_seurat$group,
      levels = group_levels
    )

  all_seurat$sample_name <-
    factor(all_seurat$sample_name,
      levels = sample_name_levels
    )

  all_seurat$barcode <- colnames(all_seurat)

  vdj_match <- match(all_seurat$barcode, annotation_stat$barcode)

  all_seurat$trd <- annotation_stat$trd[vdj_match]

  all_seurat$trg <- annotation_stat$trg[vdj_match]

  # Unmatched GEX cells have zero recovered productive TRD/TRG contigs. Keep
  # these cells for step-2 QC, doublet scoring, and pre-receptor expression plots.
  all_seurat$trd[is.na(all_seurat$trd)] <- 0

  all_seurat$trg[is.na(all_seurat$trg)] <- 0

  # Recovery percentages use all included GEX cells before receptor filtering,
  # including cells without VDJ annotations or productive TRD/TRG contigs.
  # sample_productive: productive cells / all GEX cells, plus productive contigs
  # / all contigs from included samples. The TRD/TRG/either/both recovery figure counts
  # productive chain-positive cells divided by all included GEX cells.
  # Exact counts/denominators: table/1_ReadData_productive_recovery_by_sample.csv.
  annotation_summary <- save_productive_recovery_figures(
    all_annotation, all_seurat@meta.data, table_dir,
    overwrite = force_read_data_plot,
    group_colors = color_group
  )

  # 6. Add RNA QC metrics and save the pre-filter checkpoint. These are fractions
  # of RNA counts assigned to mitochondrial/ribosomal genes, expressed as percent.
  # No mitochondrial/ribosomal, feature-count, or TRD/TRG cell cutoff is applied
  # here. Step 2 handles receptor filtering.
  all_seurat[["percent.mt"]] <-
    PercentageFeatureSet(all_seurat, pattern = "^MT-")

  all_seurat[["percent.ribo"]] <-
    PercentageFeatureSet(all_seurat, pattern = "^RP[LS]")

  save_rds_if_missing(all_seurat, seurat_before_filtering_rds, "pre-filter Seurat RDS", overwrite = force_read_data)


}

# Execute this step with the settings above.
set.seed(downstream_seed)
run_downstream_step("01_ReadData", envir = environment())
