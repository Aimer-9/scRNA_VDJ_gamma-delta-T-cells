# R version 4.5.2 (2025-10-31)
rm(list = ls())
setwd("/path/to/project")
suppressPackageStartupMessages({
library(Seurat)
library(SeuratExtend)
library(tidyverse)
library(ggpubr)
library(patchwork)
library(circlize)
library(ComplexHeatmap)
library(grid)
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
load_downstream_step("09_Vd1vs2", downstream_lib_dir, envir = environment())

# Editable parameters: review paths, thresholds, marker panels and reuse flags.
# Use the same seed across related steps; the environment can override its default.
downstream_seed <- as.integer(Sys.getenv("TCR_RANDOM_SEED", "1234"))
rds_dir <- "rds"

figure_dir <- file.path("figures", "9_Vd1vs2")

table_dir <- "table"

# Companion heatmaps summarize AUCell per sample/population; sparse columns
# remain in audit tables but are omitted from the plotted sample-level matrix.
hallmark_pseudobulk_min_cells <- 20L

seurat_celltype_rds <- file.path(rds_dir, "all_seurat_celltype.rds")

hallmark_stats_csv <- file.path(table_dir, "vd1_vd2_hallmark_celltype_stats.csv")

waterfall_top_n <- 8

hallmark_heatmap_width <- 8

hallmark_heatmap_height <- 5

selected_hallmark_heatmap_height <- 7

waterfall_width <- 10

waterfall_height <- 6

force_vd1_vs_vd2 <- FALSE

force_vd1_vs_vd2_plot <- TRUE

vd1_vd2_comparisons <- list(
  naive_vd1_vs_effector_memory_vd2 = c("Naive Vd1", "Memory Vd2"),
  effector_vd1_vs_naive_vd1 = c("Effector Vd1", "Naive Vd1"),
  effector_vd1_vs_zol_effector_vd2 = c("Effector Vd1", "ZOL Effector Vd2"),
  effector_vd1_vs_pan_effector_vd2 = c("Effector Vd1", "PAN Effector Vd2"),
  pan_effector_vd2_vs_zol_effector_vd2 = c("PAN Effector Vd2", "ZOL Effector Vd2"),
  pan_effector_vd2_vs_effector_memory_vd2 = c("PAN Effector Vd2", "Memory Vd2"),
  zol_effector_vd2_vs_effector_memory_vd2 = c("ZOL Effector Vd2", "Memory Vd2")
)

# Curated Hallmark pathways to compare functional state across every annotated
# cell type. Names follow the MSigDB/SeuratExtend Hallmark gene-set IDs.
selected_hallmark_pathways <- c(
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_INTERFERON_ALPHA_RESPONSE",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_IL2_STAT5_SIGNALING",
  "HALLMARK_IL6_JAK_STAT3_SIGNALING",
  "HALLMARK_INFLAMMATORY_RESPONSE",
  "HALLMARK_MTORC1_SIGNALING",
  "HALLMARK_GLYCOLYSIS",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "HALLMARK_UNFOLDED_PROTEIN_RESPONSE",
  "HALLMARK_MYC_TARGETS_V1",
  "HALLMARK_G2M_CHECKPOINT"
)

# Representative genes from the installed human Hallmark sets; edit these panels.
# MTORC1 panel shows transcriptional response genes, not kinase phosphorylation.
energy_metabolism_assay <- "RNA"
energy_metabolism_gene_sets <- list(
  HALLMARK_OXIDATIVE_PHOSPHORYLATION = c(
    "NDUFS1", "NDUFS2", "NDUFB8", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "ATP5F1A", "ATP5F1B"),
  HALLMARK_FATTY_ACID_METABOLISM = c(
    "CPT1A", "CPT2", "ACADM", "ACADVL", "ACOX1", "ACAA2", "ECHS1", "HADHB", "CD36", "ACSL1"),
  HALLMARK_GLYCOLYSIS = c(
    "HK2", "PFKP", "ALDOA", "TPI1", "PGK1", "PGAM1", "ENO1", "PKM", "LDHA", "G6PD"),
  HALLMARK_MTORC1_SIGNALING = c(
    "SLC7A5", "SLC1A5", "SLC2A1", "HK2", "LDHA", "PSAT1", "ASNS", "ACLY", "HMGCR", "DDIT4")
)

# Retained Vd1/Vd2 panels consolidated from former steps 14 and 16.
retained_pairwise_comparisons <- list(
  naive_vd1_vs_effector_memory_vd2 = c("Naive Vd1", "Memory Vd2"),
  effector_vd1_vs_pan_effector_vd2 = c("Effector Vd1", "PAN Effector Vd2")
)

retained_vd1_vd2_cell_types <- cell_type_levels

retained_marker_genes <- c(
  "TRDV1", "TRDV2", "TRGV9", "CCR7", "SELL", "IL7R", "TCF7", "LEF1",
  "LTB", "MAL", "BACH2", "SOX4", "NKG7", "GNLY", "PRF1", "GZMA",
  "GZMB", "GZMH", "IFNG", "TNF", "CCL3", "CCL4", "CX3CR1", "FGFBP2",
  "TBX21", "EOMES", "ZEB2", "XBP1", "CEBPB", "CD40LG", "CD70", "ICOS",
  "IL2RA", "PDCD1", "CTLA4", "LAG3", "TIGIT", "HAVCR2", "CD80", "CD86"
)

retained_module_gene_sets <- list(
  Naive_memory = c("CCR7", "SELL", "IL7R", "TCF7", "LEF1", "LTB"),
  Cytotoxicity = c("NKG7", "GNLY", "PRF1", "GZMA", "GZMB", "GZMH", "KLRD1"),
  Inflammation_activation = c("IFNG", "TNF", "CCL3", "CCL4", "CD40LG", "CD70", "IL2RA", "ICOS"),
  Checkpoint = c("PDCD1", "CTLA4", "LAG3", "TIGIT", "HAVCR2"),
  Tissue_migration = c("CX3CR1", "CXCR3", "KLRG1", "FGFBP2")
)

# Retained ZOL/PAN effector-Vd2 module-score violin consolidated from former
# step 13.
zol_pan_module_cell_types <- c("ZOL Effector Vd2", "ZOL FOXP3+ Vd2", "PAN Effector Vd2")

zol_pan_module_comparisons <- list(
  c("ZOL Effector Vd2", "ZOL FOXP3+ Vd2"),
  c("ZOL Effector Vd2", "PAN Effector Vd2"),
  c("ZOL FOXP3+ Vd2", "PAN Effector Vd2")
)

zol_pan_module_assay <- "RNA"

zol_pan_module_gene_sets <- list(
  Cytotoxicity = c("NKG7", "GNLY", "PRF1", "GZMA", "GZMB", "GZMH", "KLRD1"),
  Cytokine_inflammatory = c("IFNG", "TNF", "CCL3", "CCL4", "CXCR3"),
  Costimulation = c("CD40LG", "CD70", "ICOS", "IL2RA", "CD80", "CD86"),
  Checkpoint = c("PDCD1", "CTLA4", "LAG3", "TIGIT", "HAVCR2"),
  Proliferation = c("MKI67", "TOP2A", "STMN1", "TYMS", "HMGB2"),
  Antigen_presentation = c("HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74"),
  Stress_AP1 = c("JUN", "JUNB", "FOS", "FOSB", "DUSP1", "IER2")
)

# Workflow: helpers share the parameters and intermediate data in this step scope.
run_09_Vd1vs2 <- function() {
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  dir.create(table_dir, showWarnings = FALSE)

  # 1. Read annotated Seurat object and normalize metadata levels.
  all_seurat_celltype <- read_rds_checked(seurat_celltype_rds, "annotated Seurat RDS")

  all_seurat_celltype <- normalise_metadata_levels(all_seurat_celltype)

  # Cell-cycle composition of final annotated cells; Phase is assigned in step 4.
  cycle_stats <- summarise_celltype_cellcycle(all_seurat_celltype@meta.data)
  cycle_sample_stats <- summarise_celltype_cellcycle(all_seurat_celltype@meta.data, by_sample = TRUE)
  utils::write.csv(cycle_stats, file.path(table_dir, "cellcycle_celltype_phase_counts.csv"), row.names = FALSE)
  utils::write.csv(cycle_sample_stats, file.path(table_dir, "cellcycle_celltype_phase_counts_by_sample.csv"), row.names = FALSE)
  save_plot(plot_celltype_cellcycle_proportions(cycle_stats, "cell_type"),
    "cellcycle_phase_percent_by_celltype", 12, 8, overwrite = force_vd1_vs_vd2_plot)
  save_plot(plot_celltype_cellcycle_proportions(cycle_stats, "Phase"),
    "cellcycle_celltype_percent_by_phase", 12, 8, overwrite = force_vd1_vs_vd2_plot)

  save_energy_metabolism_dotplot(
    all_seurat_celltype,
    gene_sets = energy_metabolism_gene_sets,
    assay = energy_metabolism_assay
  )

  # 2. Score Hallmark pathways and summarize by current Vd1/Vd2 cell types.
  all_seurat_celltype <- run_hallmark_scoring(all_seurat_celltype)

  hallmark_scores <- get_hallmark_scores(all_seurat_celltype)

  hallmark_celltype_stats <- make_hallmark_celltype_stats(
    hallmark_scores,
    all_seurat_celltype
  )

  hallmark_celltype_heatmaps <- make_hallmark_celltype_heatmap(hallmark_celltype_stats)

  save_heatmap(
    hallmark_celltype_heatmaps,
    "vd1_vd2_hallmark_celltype_heatmap",
    6.27,
    max(9.69, nrow(hallmark_celltype_stats) * 0.25),
    overwrite = force_vd1_vs_vd2_plot,
    orientation = "portrait",
    fit = FALSE
  )

  selected_hallmark_celltype_heatmap <- make_hallmark_celltype_heatmap(
    hallmark_celltype_stats,
    pathways = selected_hallmark_pathways
  )

  save_heatmap(
    selected_hallmark_celltype_heatmap,
    "selected_hallmark_pathways_all_celltypes_heatmap",
    9.69,
    6.27,
    overwrite = force_vd1_vs_vd2_plot,
    orientation = "landscape"
  )

  # 3. Plot selected Vd1 versus Vd2 waterfall comparisons with SeuratExtend.
  save_hallmark_pseudobulk(hallmark_scores, all_seurat_celltype,
    "vd1_vd2_hallmark_celltype_heatmap", min_cells = hallmark_pseudobulk_min_cells,
    overwrite = force_vd1_vs_vd2_plot)

  save_hallmark_pseudobulk(hallmark_scores, all_seurat_celltype,
    "selected_hallmark_pathways_all_celltypes_heatmap", pathways = selected_hallmark_pathways,
    min_cells = hallmark_pseudobulk_min_cells, overwrite = force_vd1_vs_vd2_plot)

  waterfall_plots <- save_waterfall_plots(
    hallmark_scores,
    all_seurat_celltype,
    vd1_vd2_comparisons
  )

  retained_vd1_vd2_obj <- subset_retained_vd1_vd2(all_seurat_celltype)

  save_plot(
    plot_retained_pairwise_marker_dotplot(all_seurat_celltype),
    "vd1_vd2_pairwise_marker_dotplot",
    10,
    max(8, length(retained_marker_genes) * 0.25),
    overwrite = force_vd1_vs_vd2_plot,
    orientation = "landscape",
    fit = FALSE
  )

  save_plot(
    plot_curated_marker_dotplot(retained_vd1_vd2_obj),
    "vd1_vd2_curated_marker_dotplot",
    12,
    max(9, length(retained_marker_genes) * 0.25),
    overwrite = force_vd1_vs_vd2_plot,
    orientation = "landscape",
    fit = FALSE
  )

  save_plot(plot_retained_trdv_violin(all_seurat_celltype), "vd1_vd2_TRDV1_TRDV2_expression_violin", 10, 6, overwrite = force_vd1_vs_vd2_plot)

  retained_vd1_vd2_obj <- add_retained_module_scores(retained_vd1_vd2_obj)

  save_plot(plot_retained_module_violin(retained_vd1_vd2_obj), "vd1_vd2_module_score_violin", 16, 10, overwrite = force_vd1_vs_vd2_plot)

  # Reuse the same per-cell module scores; also summarize their distributions by cell type.
  save_plot(plot_retained_module_violin(retained_vd1_vd2_obj, group_column = "cell_type"),
    "vd1_vd2_module_score_violin_celltype", 16, 10, overwrite = force_vd1_vs_vd2_plot)

  zol_pan_cells <- rownames(all_seurat_celltype@meta.data)[as.character(all_seurat_celltype$cell_type) %in% zol_pan_module_cell_types]

  if (length(zol_pan_cells)) {
    zol_pan_obj <- subset(all_seurat_celltype, cells = zol_pan_cells)
    save_zol_pan_module_dotplot(zol_pan_obj, gene_sets = zol_pan_module_gene_sets,
      assay = zol_pan_module_assay)
    zol_pan_obj <- add_zol_pan_module_scores(zol_pan_obj)
    save_plot(plot_zol_pan_module_violin(zol_pan_obj), "zol_pan_effector_vd2_module_score_violin", 16, 10, overwrite = force_vd1_vs_vd2_plot)
  } else {
    message("[SKIP] No configured ZOL/PAN Vd2 states found for module dotplot/violin.")
  }
}

# Execute this step with the settings above.
set.seed(downstream_seed)
run_downstream_step("09_Vd1vs2", envir = environment())
