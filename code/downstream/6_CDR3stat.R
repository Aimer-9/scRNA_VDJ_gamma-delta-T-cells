# R version 4.5.2 (2025-10-31)
rm(list = ls())
setwd("/path/to/project")
suppressPackageStartupMessages({
library(Seurat)
library(SeuratExtend)
library(tidyverse)
library(ggseqlogo)
library(gplots)
library(ggpubr)
library(patchwork)
library(ggalluvial)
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
load_downstream_step("06_CDR3stat", downstream_lib_dir, envir = environment())

# Editable parameters: review paths, thresholds, marker panels and reuse flags.
# Use the same seed across related steps; the environment can override its default.
downstream_seed <- as.integer(Sys.getenv("TCR_RANDOM_SEED", "1234"))
rds_dir <- "rds"

figure_dir <- file.path("figures", "6_CDR3stat")

table_dir <- "table"

seurat_celltype_rds <- file.path(rds_dir, "all_seurat_celltype.rds")

included_annotation_rds <- file.path(rds_dir, "all_annotation_included.rds")

tcr_diversity_metrics_csv <- file.path(table_dir, "tcr_diversity_clonality_metrics.csv")

tcr_clone_size_classes_csv <- file.path(table_dir, "tcr_clone_size_classes.csv")

# Additional cell-level rarefaction; original outputs retain their definitions.
rarefaction_enabled <- TRUE

# Comparison-figure text remains above 12 pt, including exported legends/strips.
rarefaction_comparison_font_size <- 14
rarefaction_facet_spacing_mm <- 1.5
rarefaction_method_colors <- c(`Full data` = "#0072B2", Sampling = "#D55E00")

rarefaction_repeats <- 100L

rarefaction_min_cells <- 200L

# NULL selects the smallest eligible sample separately for each receptor type.
# Optional named overrides: c(TRD = 1000L, TRG = 500L, TRD_TRG_pair = 300L).
rarefaction_depths <- NULL

# Also include the common depth and full-sample endpoint on every curve.
rarefaction_curve_points <- 10L

# Coverage-standardized Hill diversity is optional and requires iNEXT.
rarefaction_coverage <- TRUE

# Additional sample x lineage analyses use the annotated Vd1/Vd2 cell types.
rarefaction_by_lineage <- TRUE

# NULL considers all conditions, including PAN when eligible cells are present.
# Optional focus: c("Unexpanded", "Blank", "MSH2", "PAN").
rarefaction_lineage_groups <- NULL

# One retains descriptive single-sample groups; set 2 or 3 for stricter inclusion.
rarefaction_lineage_min_samples_per_group <- 1L

# Each lineage chooses its own depths unless explicitly overridden here.
rarefaction_lineage_depths <- list(Vd1 = NULL, Vd2 = NULL)

# Direct Unexpanded comparison uses productive TRDV1-only/TRDV2-only calls; dual-call cells are excluded.
unexpanded_lineage_comparison_enabled <- TRUE
# NULL selects a common depth across both lineages, separately per receptor type.
# Optional named override: c(TRD = 500L, TRG = 500L, TRD_TRG_pair = 300L).
unexpanded_lineage_comparison_depths <- NULL

# Productive TRDV1/TRDV2 contigs classify cells; proportions use all final cells.
lineage_proportion_colors <- c(Vd1 = "#0072B2", Vd2 = "#D55E00", Both = "#CC79A7", Other = "#BDBDBD")

# Maximum shared sequences in the single heatmap; all sequences remain in CSV.
shared_vd1_max_sequences <- 30L

# VDJ-presence UMAPs moved from step 4; use the final annotated-cell embedding.
v_gene_umap_features <- c("Vd1", "Vd2", "Vg9", "Vg4")
v_gene_umap_colors <- c("false" = "#D3D3D3", "true" = "#FF4B1F")

top_cdr3_n <- 100

top_cdr3_plot_limit <- 10

logo_grid_width <- 8

logo_height_per_group <- 2.2

logo_min_height <- 4

cdr3_length_a4_width <- 11.69

cdr3_length_a4_height <- 8.27

cdr3_length_celltype_width <- 16
cdr3_length_celltype_height <- 12

expanded_cdr3_label <- "CALDTTFPIGDRGYTDKLIF"

force_cdr3_stat <- FALSE

force_cdr3_stat_plot <- TRUE

vd2_cell_types <- c(
  "Memory Vd2",
  "Pre-activated Vd2",
  "ZOL Effector Vd2",
  "ZOL FOXP3+ Vd2",
  "PAN Effector Vd2"
)

vd1_cell_types <- c(
  "Naive Vd1",
  "Pre-activated Vd1",
  "Effector Vd1"
)

cdr3_logo_sets <- list(
  list(
    chain = "TRD",
    length = 19,
    prefix = "VDJ_CDR3d_length_19_TRDV1_sequence_logo",
    title = "TRDV1 CDR3δ Length 19 AA",
    groups = list(
      "Naive Vd1" = "Naive Vd1",
      "Pre-activated Vd1" = "Pre-activated Vd1",
      "Effector Vd1" = "Effector Vd1"
    )
  ),
  list(
    chain = "TRD",
    length = 16,
    prefix = "VDJ_CDR3d_length_16_TRDV2_sequence_logo",
    title = "TRDV2 CDR3δ Length 16 AA",
    groups = list(
      "Memory Vd2" = "Memory Vd2",
      "Pre-activated Vd2" = "Pre-activated Vd2",
      "ZOL Effector Vd2" = "ZOL Effector Vd2",
      "ZOL FOXP3+ Vd2" = "ZOL FOXP3+ Vd2",
      "PAN Effector Vd2" = "PAN Effector Vd2"
    )
  ),
  list(
    chain = "TRD",
    length = 18,
    prefix = "VDJ_CDR3d_length_18_TRDV2_sequence_logo",
    title = "TRDV2 CDR3δ Length 18 AA",
    groups = list(
      "Memory Vd2" = "Memory Vd2",
      "Pre-activated Vd2" = "Pre-activated Vd2",
      "ZOL Effector Vd2" = "ZOL Effector Vd2",
      "ZOL FOXP3+ Vd2" = "ZOL FOXP3+ Vd2",
      "PAN Effector Vd2" = "PAN Effector Vd2"
    )
  ),
  list(
    chain = "TRG",
    length = 13,
    prefix = "VDJ_CDR3g_length_13_TRDV1_sequence_logo",
    title = "TRDV1 CDR3γ Length 13 AA",
    groups = list(
      "Naive Vd1" = "Naive Vd1",
      "Pre-activated Vd1" = "Pre-activated Vd1",
      "Effector Vd1" = "Effector Vd1"
    )
  ),
  list(
    chain = "TRG",
    length = 16,
    prefix = "VDJ_CDR3g_length_16_TRDV2_sequence_logo",
    title = "TRDV2 CDR3γ Length 16 AA",
    groups = list(
      "Memory Vd2" = "Memory Vd2",
      "Pre-activated Vd2" = "Pre-activated Vd2",
      "ZOL Effector Vd2" = "ZOL Effector Vd2",
      "ZOL FOXP3+ Vd2" = "ZOL FOXP3+ Vd2",
      "PAN Effector Vd2" = "PAN Effector Vd2"
    )
  )
)

# Workflow: helpers share the parameters and intermediate data in this step scope.
run_06_CDR3stat <- function() {
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  dir.create(table_dir, showWarnings = FALSE)

  # 1. Read final cell-type object and included productive VDJ annotations.
  all_seurat_celltype <- readRDS(seurat_celltype_rds)

  all_annotation_included <- readRDS(included_annotation_rds)

  normalised <- normalise_metadata_levels(all_seurat_celltype, all_annotation_included)

  all_seurat_celltype <- normalised$seurat

  all_annotation_included <- normalised$annotation

  rm(normalised)

  # Final-cell V-gene UMAPs now belong to repertoire characterization in step 6.
  v_gene_umap_obj <- all_seurat_celltype
  if (!all(v_gene_umap_features %in% colnames(v_gene_umap_obj@meta.data)))
    v_gene_umap_obj <- add_v_gene_metadata(v_gene_umap_obj, all_annotation_included)
  save_plot(plot_v_gene_presence_umaps(v_gene_umap_obj, features = v_gene_umap_features,
    colors = v_gene_umap_colors, ncol = 2), "all_seurat_4_umap_vd12_vg49", 12, 6,
    overwrite = force_cdr3_stat_plot)
  rm(v_gene_umap_obj)

  shared_vd1_cdr3 <- summarise_shared_vd1_cdr3(all_annotation_included, all_seurat_celltype[[]])
  write.csv(shared_vd1_cdr3$counts,
    file.path(table_dir, "Unexpanded_AB3_Vd1_shared_CDR3_counts.csv"), row.names = FALSE)
  write.csv(shared_vd1_cdr3$samples,
    file.path(table_dir, "Unexpanded_AB3_Vd1_shared_CDR3_sample_summary.csv"), row.names = FALSE)
  shared_vd1_plot <- plot_shared_vd1_cdr3(shared_vd1_cdr3, max_sequences = shared_vd1_max_sequences)
  save_plot(shared_vd1_plot, "Unexpanded_AB3_Vd1_shared_CDR3_heatmap", 14,
    max(6, length(unique(shared_vd1_plot$data$cdr3)) * .32 + 3),
    overwrite = force_cdr3_stat_plot, fit = FALSE)

  # Restrict VDJ records to the final Seurat cell set before assigning receptor categories.
  # The denominator is all cells in that same object, including cells without TRD calls.
  final_cell_vdj_annotation <- all_annotation_included[
    all_annotation_included$barcode %in% colnames(all_seurat_celltype), , drop = FALSE]
  sample_lineage_proportions <- summarise_sample_lineage_proportions(
    final_cell_vdj_annotation, all_seurat_celltype[[]])
  write.csv(sample_lineage_proportions,
    file.path(table_dir, "TCR_sample_Vd1_Vd2_proportions.csv"), row.names = FALSE)
  save_plot(plot_sample_lineage_proportions(sample_lineage_proportions,
    colors = lineage_proportion_colors), "TCR_sample_Vd1_Vd2_proportions", 16,
    max(8, length(unique(sample_lineage_proportions$sample_name)) * .45 + 3),
    overwrite = force_cdr3_stat_plot, fit = FALSE)

  # 2. Inspect duplicated TRD CDR3 calls within single cells.
  duplicated_trd_cdr3 <- all_annotation_included %>%
    filter(chain == "TRD") %>%
    group_by(barcode, cdr3) %>%
    tally() %>%
    arrange(desc(n))

  duplicated_trd_cdr3 %>%
    filter(n > 1)

  # 3. Plot top CDR3 clone frequencies by sample.
  plot_top_cdr3_samples <- plot_top_cdr3_by_sample(all_annotation_included)

  save_plot(plot_top_cdr3_samples, "top200_cdr3_samples", 16, 14, overwrite = force_cdr3_stat_plot)

  # 4. Highlight the MSH2-associated TRD CDR3; retain it in all statistics.
  expanded_cdr3_barcodes <- all_annotation_included %>%
    filter(chain == "TRD", cdr3 == expanded_cdr3_label) %>%
    pull(barcode)

  umap_mark <- plot_marked_cdr3_umap(all_seurat_celltype, expanded_cdr3_barcodes)

  cluster_distr_mark <- plot_marked_cdr3_distribution(all_seurat_celltype, expanded_cdr3_barcodes)

  save_plot(umap_mark, "umap_mark", 8, 6, overwrite = force_cdr3_stat_plot)

  save_plot(cluster_distr_mark, "cluster_distr_mark", 8, 6, overwrite = force_cdr3_stat_plot)

  # 5. Plot cell-type CDR3 frequencies using all included productive annotations.
  plot_top_cdr3_cell_type <- plot_top_cdr3_by_cell_type(all_annotation_included)

  save_plot(plot_top_cdr3_cell_type, "top200_cdr3_cell_type", 16, 12, overwrite = force_cdr3_stat_plot)

  # 6. Summarize TCR diversity, clonality, and clone-size classes by condition group.
  tcr_diversity_metrics <- calculate_tcr_diversity_metrics(all_annotation_included)

  write_csv_if_missing(
    tcr_diversity_metrics,
    tcr_diversity_metrics_csv,
    "TCR diversity and clonality metrics CSV",
    overwrite = force_cdr3_stat
  )

  tcr_diversity_clonality_boxplot <- plot_tcr_diversity_clonality(
    tcr_diversity_metrics,
    show_stats = FALSE
  )

  save_plot(
    tcr_diversity_clonality_boxplot,
    "TCR_diversity_clonality_boxplot",
    16,
    10,
    overwrite = force_cdr3_stat_plot
  )

  tcr_diversity_clonality_boxplot_with_stats <- plot_tcr_diversity_clonality(
    tcr_diversity_metrics,
    show_stats = TRUE
  )

  save_plot(
    tcr_diversity_clonality_boxplot_with_stats,
    "TCR_diversity_clonality_boxplot_with_stats",
    16,
    14,
    overwrite = force_cdr3_stat_plot
  )

  tcr_clone_size_classes <- calculate_clone_size_classes(all_annotation_included)

  write_csv_if_missing(
    tcr_clone_size_classes,
    tcr_clone_size_classes_csv,
    "TCR clone-size class CSV",
    overwrite = force_cdr3_stat
  )

  tcr_clone_size_stacked_bar <- plot_clone_size_stacked_bar(tcr_clone_size_classes)

  save_plot(
    tcr_clone_size_stacked_bar,
    "TCR_clone_size_class_stacked_bar",
    10,
    5.5,
    overwrite = force_cdr3_stat_plot
  )

  # 7. Plot CDR3 length distributions by chain and cell type.
  # Productive-contig lengths; both-call and unassigned cells remain in the audit table.
  write.csv(summarise_cdr3_lengths(all_annotation_included),
    file.path(table_dir, "VDJ_CDR3_length_by_sample_and_VDJ_lineage.csv"), row.names = FALSE)

  cdr3_length_trg_lineplot <- plot_cdr3_length_distribution(
    all_annotation_included,
    "TRG"
  )

  save_plot(
    cdr3_length_trg_lineplot,
    "VDJ_CDR3_length_TRG_lineplot",
    cdr3_length_a4_width,
    cdr3_length_a4_height,
    overwrite = force_cdr3_stat_plot
  )

  # Companion TRG view pools productive contigs within each annotated cell type.
  write.csv(summarise_cdr3_lengths(all_annotation_included, group_column = "cell_type"),
    file.path(table_dir, "VDJ_CDR3_length_by_celltype_and_VDJ_lineage.csv"), row.names = FALSE)
  save_plot(plot_cdr3_length_distribution(all_annotation_included, "TRG", group_column = "cell_type"),
    "VDJ_CDR3_length_TRG_lineplot_celltype", cdr3_length_celltype_width, cdr3_length_celltype_height,
    overwrite = force_cdr3_stat_plot, fit = FALSE)

  save_plot(plot_cdr3_length_distribution(all_annotation_included, "TRD", group_column = "cell_type"),
    "VDJ_CDR3_length_TRD_lineplot_celltype", cdr3_length_celltype_width, cdr3_length_celltype_height,
    overwrite = force_cdr3_stat_plot, fit = FALSE)

  cdr3_length_trd_lineplot <- plot_cdr3_length_distribution(
    all_annotation_included,
    "TRD"
  )

  save_plot(
    cdr3_length_trd_lineplot,
    "VDJ_CDR3_length_TRD_lineplot",
    cdr3_length_a4_width,
    cdr3_length_a4_height,
    overwrite = force_cdr3_stat_plot
  )

  # 8. Generate sequence logos for selected CDR3 length peaks.
  for (logo_set in cdr3_logo_sets) {
    logo_grid <- make_logo_grid(all_annotation_included, logo_set)
    save_plot(
      logo_grid,
      logo_set$prefix,
      logo_grid_width,
      get_logo_grid_height(logo_set),
      overwrite = force_cdr3_stat_plot
    )
  }

  # Additional outputs only. Existing repertoire tables, clone-size plots, and
  # full-data diversity/clonality results above remain unchanged.
  if (rarefaction_enabled) {
    tcr_rarefaction <- save_tcr_rarefaction(all_annotation_included,
      seed = downstream_seed, repeats = rarefaction_repeats,
      min_cells = rarefaction_min_cells, depths = rarefaction_depths,
      curve_points = rarefaction_curve_points, coverage = rarefaction_coverage,
      overwrite = force_cdr3_stat_plot)
  }

  # Separate Vd1/Vd2 outputs retain pooled analyses and original repertoire results.
  if (rarefaction_enabled && rarefaction_by_lineage) {
    tcr_lineage_rarefaction <- save_tcr_lineage_rarefaction(all_annotation_included,
      all_seurat_celltype@meta.data, vd1_types = vd1_cell_types, vd2_types = vd2_cell_types,
      groups = rarefaction_lineage_groups,
      min_samples_per_group = rarefaction_lineage_min_samples_per_group,
      seed = downstream_seed, repeats = rarefaction_repeats, min_cells = rarefaction_min_cells,
      depths = rarefaction_lineage_depths, curve_points = rarefaction_curve_points,
      coverage = rarefaction_coverage, overwrite = force_cdr3_stat_plot)
  }
  # Matched within-Unexpanded VDJ-defined comparison; excludes cells with both TRDV1 and TRDV2 calls.
  if (rarefaction_enabled && unexpanded_lineage_comparison_enabled) {
    unexpanded_lineage_diversity <- save_unexpanded_lineage_diversity(all_annotation_included,
      all_seurat_celltype@meta.data,
      seed = downstream_seed, repeats = rarefaction_repeats, min_cells = rarefaction_min_cells,
      depths = unexpanded_lineage_comparison_depths, overwrite = force_cdr3_stat_plot)
  }

}

# Execute this step with the settings above.
set.seed(downstream_seed)
run_downstream_step("06_CDR3stat", envir = environment())
