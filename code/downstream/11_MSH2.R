# R version 4.5.2 (2025-10-31)
rm(list = ls())
setwd("/path/to/project")
suppressPackageStartupMessages({
library(Seurat)
library(SeuratExtend)
library(tidyverse)
library(ggpubr)
library(patchwork)
library(ComplexHeatmap)
library(circlize)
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
load_downstream_step("11_MSH2", downstream_lib_dir, envir = environment())

# Editable parameters: review paths, thresholds, marker panels and reuse flags.
# Use the same seed across related steps; the environment can override its default.
downstream_seed <- as.integer(Sys.getenv("TCR_RANDOM_SEED", "1234"))
rds_dir <- "rds"

figure_dir <- file.path("figures", "11_MSH2")

table_dir <- "table"

# Companion heatmaps summarize AUCell per sample/population; sparse columns
# remain in audit tables but are omitted from the plotted sample-level matrix.
hallmark_pseudobulk_min_cells <- 20L

seurat_celltype_rds <- file.path(rds_dir, "all_seurat_celltype.rds")

included_annotation_rds <- file.path(rds_dir, "all_annotation_included.rds")

marker_cell_table <- file.path(table_dir, "msh2_marker_cdr3_cells.csv")

marker_summary_table <- file.path(table_dir, "msh2_marker_group_summary.csv")

hallmark_stats_table <- file.path(table_dir, "msh2_marker_hallmark_stats.csv")

hallmark_delta_table <- file.path(table_dir, "msh2_marker_hallmark_delta.csv")

effector_score_table <- file.path(table_dir, "msh2_marker_effector_score_summary.csv")

centroid_distance_table <- file.path(table_dir, "msh2_marker_umap_centroid_distance.csv")

centroid_distance_summary_table <- file.path(table_dir, "msh2_marker_umap_centroid_distance_summary.csv")

de_marker_table <- file.path(table_dir, "msh2_marker_de_markers.csv")

cdr3g_pair_summary_table <- file.path(table_dir, "msh2_marker_cdr3g_to_caldttfpigdrgytdklif_top10.csv")

cdr3d_pair_summary_table <- file.path(table_dir, "msh2_marker_top_cdr3g_to_cdr3d_top10.csv")

msh2_same_sample_name <- "MSH2_3"

# Same-PBMC reference for the per-sample marker detection figure.
msh2_marker_pbmc_reference_sample <- "Blank_3"
msh2_marker_detection_samples <- c("Blank_3", "AB3_3", "PAN_3", "MSH2_3")

msh2_same_sample_label <- "Non-Marker"

msh2_marker_cdr3 <- "CALDTTFPIGDRGYTDKLIF"

top_msh2_cdr3g_n <- 10

# Control is limited to Blank/MSH2; other pre-activated Vd1 cells stay separate.
nonmarker_control_groups <- c("Blank", "MSH2")
msh2_other_vd1_label <- "Other pre-activated Vδ1"

marker_levels <- c("Naive", "Control", "Non-Marker", "Marker", "Effector", msh2_other_vd1_label)

marker_colors <- c(
  "Naive" = "#009E73",
  "Control" = "grey75",
  "Non-Marker" = "#756BB1",
  "Marker" = "#D62728",
  "Effector" = "#0072B2",
  stats::setNames("#E6AB02", msh2_other_vd1_label)
)

vd1_marker_gene_classes <- tribble(
  ~gene_class, ~gene, ~marker_dotplot, ~effector_score,
  "Naive/memory", "CCR7", TRUE, FALSE,
  "Naive/memory", "SELL", TRUE, FALSE,
  "Naive/memory", "IL7R", TRUE, FALSE,
  "Naive/memory", "TCF7", TRUE, FALSE,
  "Naive/memory", "LEF1", TRUE, FALSE,
  "Naive/memory", "LTB", TRUE, FALSE,
  "Naive/memory", "BACH2", TRUE, FALSE,
  "Naive/memory", "MAL", TRUE, FALSE,
  "Cytotoxicity", "NKG7", FALSE, TRUE,
  "Cytotoxicity", "GNLY", FALSE, TRUE,
  "Cytotoxicity", "PRF1", FALSE, TRUE,
  "Cytotoxicity", "GZMA", TRUE, TRUE,
  "Cytotoxicity", "GZMB", TRUE, TRUE,
  "Cytotoxicity", "GZMH", TRUE, TRUE,
  "Inflammatory cytokine", "IFNG", TRUE, TRUE,
  "Inflammatory cytokine", "TNF", TRUE, TRUE,
  "Inflammatory cytokine", "CCL3", FALSE, TRUE,
  "Inflammatory cytokine", "CCL4", FALSE, TRUE,
  "Costimulation activation", "CD40LG", TRUE, TRUE,
  "Costimulation activation", "CD70", TRUE, TRUE,
  "Costimulation activation", "IL2RA", TRUE, TRUE,
  "Costimulation activation", "ICOS", FALSE, TRUE,
  "Checkpoint exhaustion", "CTLA4", TRUE, FALSE,
  "Checkpoint exhaustion", "PDCD1", TRUE, FALSE,
  "Checkpoint exhaustion", "LAG3", TRUE, FALSE,
  "Checkpoint exhaustion", "HAVCR2", TRUE, FALSE,
  "Checkpoint exhaustion", "TIGIT", TRUE, FALSE,
  "Migration NK effector", "CX3CR1", FALSE, TRUE,
  "Migration NK effector", "KLRD1", FALSE, TRUE,
  "Migration NK effector", "KLRG1", FALSE, TRUE
)

vd1_marker_gene_classes$gene_class <- factor(
  vd1_marker_gene_classes$gene_class,
  levels = unique(vd1_marker_gene_classes$gene_class)
)

vd1_marker_genes <- vd1_marker_gene_classes %>%
  filter(marker_dotplot) %>%
  pull(gene)

vd1_effector_activation_genes <- vd1_marker_gene_classes %>%
  filter(effector_score) %>%
  pull(gene)

vd1_hallmark_pathways <- c(
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_P53_PATHWAY",
  "HALLMARK_WNT_BETA_CATENIN_SIGNALING",
  "HALLMARK_INTERFERON_ALPHA_RESPONSE",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_IL6_JAK_STAT3_SIGNALING",
  "HALLMARK_INFLAMMATORY_RESPONSE",
  "HALLMARK_MTORC1_SIGNALING",
  "HALLMARK_FATTY_ACID_METABOLISM",
  "HALLMARK_TGF_BETA_SIGNALING",
  "HALLMARK_APOPTOSIS",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "HALLMARK_MITOTIC_SPINDLE",
  "HALLMARK_DNA_REPAIR"
)

force_msh2 <- FALSE

force_msh2_plot <- TRUE

# Workflow: helpers share the parameters and intermediate data in this step scope.
run_11_MSH2 <- function() {
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  dir.create(table_dir, showWarnings = FALSE)

  # 1. Read annotated cells and productive VDJ annotations.
  all_seurat_celltype <- read_rds_checked(seurat_celltype_rds, "annotated Seurat RDS")

  all_annotation_included <- read_rds_checked(included_annotation_rds, "included VDJ annotation RDS")

  normalised <- normalise_msh2_metadata_levels(all_seurat_celltype, all_annotation_included)

  all_seurat_celltype <- normalised$seurat

  all_annotation_included <- normalised$annotation

  save_marker_cdr3_sample_barplot(
    all_annotation_included, all_seurat_celltype@meta.data,
    marker_cdr3 = msh2_marker_cdr3, marker_sample = msh2_same_sample_name,
    reference_sample = msh2_marker_pbmc_reference_sample, samples = msh2_marker_detection_samples
  )

  # 2. Mark cells carrying the MSH2-expanded TRD CDR3 sequence.
  save_marker_pairing_counts(
    all_annotation_included, all_seurat_celltype@meta.data, marker_cdr3 = msh2_marker_cdr3
  )

  msh2_marker_cells <- get_marker_barcodes(all_annotation_included, msh2_marker_cdr3)

  write_csv_if_missing(msh2_marker_cells, marker_cell_table, "MSH2 marker CDR3 cell table", overwrite = force_msh2)

  all_seurat_celltype <- add_msh2_marker_metadata(all_seurat_celltype, msh2_marker_cells, all_annotation_included)

  # Refresh computed group tables so cached exports cannot retain the old pooled labels.
  marker_summary <- make_marker_summary(all_seurat_celltype)

  write_csv_if_missing(marker_summary, marker_summary_table, "MSH2 marker group summary table", overwrite = TRUE)

  marker_cdr3g_pairs <- make_marker_cdr3g_pairs(all_annotation_included, msh2_marker_cells, msh2_marker_cdr3)

  marker_cdr3g_summary <- summarise_marker_cdr3g_pairs(marker_cdr3g_pairs, msh2_marker_cdr3)

  write_csv_if_missing(
    marker_cdr3g_summary,
    cdr3g_pair_summary_table,
    "MSH2 marker paired CDR3γ summary table",
    overwrite = force_msh2
  )

  marker_cdr3g_sankey <- plot_marker_cdr3g_sankey(marker_cdr3g_summary, top_n = top_msh2_cdr3g_n)

  if (!is.null(marker_cdr3g_sankey)) {
    save_plot(
      marker_cdr3g_sankey,
      "msh2_marker_cdr3g_to_caldttfpigdrgytdklif_top10_sankey",
      12,
      8,
      overwrite = force_msh2_plot
    )
  } else {
    message("[SKIP] No paired CDR3γ records available for MSH2 marker Sankey.")
  }

  top_cdr3g_cdr3d_summary <- summarise_top_cdr3g_cdr3d_pairs(
    all_annotation_included,
    marker_cdr3g_summary,
    top_n = top_msh2_cdr3g_n
  )

  write_csv_if_missing(
    top_cdr3g_cdr3d_summary,
    cdr3d_pair_summary_table,
    "MSH2 marker top CDR3γ paired CDR3δ summary table",
    overwrite = force_msh2
  )

  top_cdr3g_cdr3d_sankey <- plot_top_cdr3g_to_cdr3d_sankey(
    top_cdr3g_cdr3d_summary,
    marker_cdr3 = msh2_marker_cdr3,
    top_n = top_msh2_cdr3g_n
  )

  if (!is.null(top_cdr3g_cdr3d_sankey)) {
    save_plot(
      top_cdr3g_cdr3d_sankey,
      "msh2_marker_top_cdr3g_to_cdr3d_top10_sankey",
      12,
      8,
      overwrite = force_msh2_plot
    )
  } else {
    message("[SKIP] No paired CDR3δ records available for top MSH2-associated CDR3γ Sankey.")
  }

  combined_pair_sankey <- plot_combined_marker_pair_sankey(
    marker_cdr3g_summary,
    top_cdr3g_cdr3d_summary,
    marker_cdr3 = msh2_marker_cdr3,
    top_n = top_msh2_cdr3g_n
  )

  if (!is.null(combined_pair_sankey)) {
    save_plot(
      combined_pair_sankey,
      "msh2_marker_cdr3g_cdr3d_pairing_combined_sankey",
      12,
      14,
      orientation = "portrait",
      overwrite = force_msh2_plot
    )
  } else {
    message("[SKIP] No complete CDR3γ/CDR3δ records available for combined MSH2 pairing Sankey.")
  }

  marker_umap <- plot_marker_umap(all_seurat_celltype)

  if (!is.null(marker_umap)) {
    save_plot(marker_umap, "msh2_marker_cdr3_umap", 10, 8, overwrite = force_msh2_plot)
  } else {
    message("[SKIP] No marker/non-marker cells available for MSH2 CDR3 UMAP.")
  }

  marker_celltype_composition <- plot_marker_celltype_composition(marker_summary)

  if (!is.null(marker_celltype_composition)) {
    save_plot(marker_celltype_composition, "msh2_marker_celltype_composition", 7, 5, overwrite = force_msh2_plot)
  }

  # 3. Compare Vd1 marker, non-marker, naive, and effector groups by Hallmark activity.
  all_seurat_celltype_vd1 <- subset_vd1_and_label_marker_groups(all_seurat_celltype, msh2_marker_cells, all_annotation_included)

  all_seurat_celltype_vd1 <- join_assay_layers_if_needed(all_seurat_celltype_vd1)

  same_sample_membership <- msh2_same_sample_membership(all_seurat_celltype_vd1@meta.data,
    all_annotation_included, msh2_marker_cdr3, sample_name = msh2_same_sample_name)

  all_seurat_celltype_vd1$MSH2_same_sample_nonmarker <- same_sample_membership$nonmarker

  write.csv(same_sample_membership,
    file.path(table_dir, "msh2_marker_same_sample_control_membership.csv"), row.names = FALSE)

  # Non-Marker is now an explicit, disjoint population; do not duplicate it in aggregation.
  extra_controls <- list()
  comparison_membership <- get_msh2_comparison_labels(all_seurat_celltype_vd1@meta.data,
    msh2_marker_cells, all_annotation_included)
  write.csv(comparison_membership,
    file.path(table_dir, "msh2_marker_comparison_cell_membership.csv"), row.names = FALSE)

  marker_group_umap <- plot_marker_group_umap(all_seurat_celltype_vd1)

  save_plot(marker_group_umap, "msh2_marker_group_vd1_umap", 10, 8, overwrite = force_msh2_plot)

  save_plot(plot_marker_nonmarker_vd1_umap(all_seurat_celltype_vd1),
    "msh2_marker_nonmarker_vd1_umap", 10, 8, overwrite = force_msh2_plot)

  all_seurat_celltype_vd1 <- add_effector_activation_score(all_seurat_celltype_vd1, vd1_effector_activation_genes)

  effector_score_summary <- summarise_effector_activation_score(all_seurat_celltype_vd1)

  write_csv_if_missing(
    effector_score_summary,
    effector_score_table,
    "MSH2 marker effector activation score summary",
    overwrite = TRUE
  )

  effector_score_plot <- plot_effector_activation_score(all_seurat_celltype_vd1)

  if (!is.null(effector_score_plot)) {
    save_plot(effector_score_plot, "msh2_marker_effector_activation_score", 7, 5, overwrite = force_msh2_plot)
  }

  centroid_distances <- calculate_umap_centroid_distances(all_seurat_celltype_vd1)

  if (nrow(centroid_distances) > 0) {
    write_csv_if_missing(
      centroid_distances,
      centroid_distance_table,
      "MSH2 marker UMAP centroid-distance table",
      overwrite = TRUE
    )
    centroid_distance_summary <- summarise_umap_centroid_distances(centroid_distances)
    write_csv_if_missing(
      centroid_distance_summary,
      centroid_distance_summary_table,
      "MSH2 marker UMAP centroid-distance summary",
      overwrite = TRUE
    )
    centroid_distance_plot <- plot_umap_centroid_distances(centroid_distances)
    if (!is.null(centroid_distance_plot)) {
      save_plot(centroid_distance_plot, "msh2_marker_umap_centroid_distance", 7, 5, overwrite = force_msh2_plot)
    }
  } else {
    message("[SKIP] No MSH2 marker UMAP centroid-distance output available.")
  }

  marker_group_de <- run_marker_group_de(
    all_seurat_celltype_vd1,
    comparisons = list(
      marker_vs_control = c("Marker", "Control"),
      marker_vs_nonmarker = c("Marker", "Non-Marker"),
      marker_vs_naive = c("Marker", "Naive"),
      marker_vs_effector = c("Marker", "Effector")
    )
  )

  same_sample_cells <- same_sample_membership$cell_id[
    same_sample_membership$marker | same_sample_membership$nonmarker]

  if (any(same_sample_membership$marker) && any(same_sample_membership$nonmarker)) {
    same_sample_obj <- subset(all_seurat_celltype_vd1, cells = same_sample_cells)
    same_sample_obj$MSH2_marker_group <- factor(ifelse(
      colnames(same_sample_obj) %in% same_sample_membership$cell_id[same_sample_membership$marker],
      "Marker", msh2_same_sample_label), levels = c("Marker", msh2_same_sample_label))
    Idents(same_sample_obj) <- "MSH2_marker_group"
    same_sample_obj <- NormalizeData(same_sample_obj, assay = "RNA", verbose = FALSE)
    # One sample supports descriptive effects, not replicate-level inference.
    same_sample_effects <- Seurat::FoldChange(same_sample_obj, ident.1 = "Marker",
      ident.2 = msh2_same_sample_label, assay = "RNA", slot = "data") %>%
      rownames_to_column("gene")
    same_sample_effects$sample_name <- msh2_same_sample_name
    same_sample_effects$n_marker <- sum(same_sample_membership$marker)
    same_sample_effects$n_nonmarker <- sum(same_sample_membership$nonmarker)
    same_sample_effects$inference <- "Descriptive single-sample fold changes; no biological-replicate p-values"
    write.csv(same_sample_effects,
      file.path(table_dir, "msh2_marker_vs_same_sample_nonmarker_expression.csv"), row.names = FALSE)
    save_msh2_same_sample_figures(same_sample_obj, msh2_same_sample_label, msh2_same_sample_name,
      vd1_marker_genes, vd1_effector_activation_genes, overwrite = force_msh2_plot)
    rm(same_sample_obj)
  }

  if (nrow(marker_group_de) > 0) {
    write_csv_if_missing(marker_group_de, de_marker_table, "MSH2 marker differential-expression table", overwrite = TRUE)
  } else {
    message("[SKIP] No MSH2 marker differential-expression comparisons available to save.")
  }

  all_seurat_celltype_vd1 <- GeneSetAnalysis(all_seurat_celltype_vd1, genesets = hall50$human)

  hallmark_scores <- all_seurat_celltype_vd1@misc$AUCell$genesets

  hallmark_stats <- CalcStats(hallmark_scores, f = all_seurat_celltype_vd1$MSH2_marker_group)

  write_csv_if_missing(
    as.data.frame(hallmark_stats) %>% rownames_to_column("pathway"),
    hallmark_stats_table,
    "MSH2 marker Hallmark stats table",
    overwrite = TRUE
  )

  hallmark_heatmap_marker <- make_hallmark_heatmap(
    hallmark_scores,
    all_seurat_celltype_vd1$MSH2_marker_group
  )

  save_plot(hallmark_heatmap_marker, "msh2_marker_hallmark_heatmap", 10, max(8, nrow(hallmark_stats) * 0.25), overwrite = force_msh2_plot, orientation = "landscape", fit = FALSE)

  hallmark_heatmap_marker_sub <- make_hallmark_heatmap(
    hallmark_scores,
    all_seurat_celltype_vd1$MSH2_marker_group,
    pathways = vd1_hallmark_pathways,
    column_angle = 60,
    square_cells = TRUE
  )

  save_plot(hallmark_heatmap_marker_sub, "msh2_marker_hallmark_heatmap_selected", 10, max(8, length(vd1_hallmark_pathways) * 0.25), overwrite = force_msh2_plot, orientation = "landscape", fit = FALSE)

  save_hallmark_pseudobulk(hallmark_scores, all_seurat_celltype_vd1,
    "msh2_marker_hallmark_heatmap", population_cols = "MSH2_marker_group",
    min_cells = hallmark_pseudobulk_min_cells, extra_populations = extra_controls,
    overwrite = force_msh2_plot)

  save_hallmark_pseudobulk(hallmark_scores, all_seurat_celltype_vd1,
    "msh2_marker_hallmark_heatmap_selected", population_cols = "MSH2_marker_group",
    pathways = vd1_hallmark_pathways, min_cells = hallmark_pseudobulk_min_cells,
    extra_populations = extra_controls, overwrite = force_msh2_plot)

  if (any(same_sample_membership$marker) && any(same_sample_membership$nonmarker)) {
    positive_cells <- same_sample_membership$cell_id[same_sample_membership$marker]
    negative_cells <- same_sample_membership$cell_id[same_sample_membership$nonmarker]
    same_sample_delta <- data.frame(pathway = rownames(hallmark_scores),
      marker_mean_auc = rowMeans(hallmark_scores[, positive_cells, drop = FALSE]),
      nonmarker_mean_auc = rowMeans(hallmark_scores[, negative_cells, drop = FALSE]),
      n_marker = length(positive_cells), n_nonmarker = length(negative_cells))
    same_sample_delta$delta <- same_sample_delta$marker_mean_auc - same_sample_delta$nonmarker_mean_auc
    save_msh2_same_sample_hallmarks(hallmark_scores, same_sample_membership,
      msh2_same_sample_label, msh2_same_sample_name, vd1_hallmark_pathways, overwrite = force_msh2_plot)
    write.csv(same_sample_delta, file.path(table_dir, "msh2_marker_same_sample_hallmark_delta.csv"), row.names = FALSE)
  }

  delta_marker_vs_control <- calculate_hallmark_delta(
    hallmark_scores, all_seurat_celltype_vd1$MSH2_marker_group,
    "Marker", "Control", "marker_vs_control")
  save_delta_plot_if_available(delta_marker_vs_control,
    "msh2_marker_vs_control_hallmark_delta", 10, 6)

  delta_marker_vs_nonmarker <- calculate_hallmark_delta(
    hallmark_scores,
    all_seurat_celltype_vd1$MSH2_marker_group,
    "Marker",
    "Non-Marker",
    "marker_vs_nonmarker"
  )

  delta_marker_vs_effector <- calculate_hallmark_delta(
    hallmark_scores,
    all_seurat_celltype_vd1$MSH2_marker_group,
    "Marker",
    "Effector",
    "marker_vs_effector"
  )

  hallmark_delta <- bind_rows(delta_marker_vs_control, delta_marker_vs_nonmarker, delta_marker_vs_effector)

  if (nrow(hallmark_delta) > 0) {
    write_csv_if_missing(hallmark_delta, hallmark_delta_table, "MSH2 marker Hallmark delta table", overwrite = TRUE)
  } else {
    message("[SKIP] No MSH2 marker Hallmark delta comparisons available to save.")
  }

  save_delta_plot_if_available(
    delta_marker_vs_nonmarker,
    "msh2_marker_vs_nonmarker_hallmark_delta",
    10,
    6
  )

  save_delta_plot_if_available(
    delta_marker_vs_effector,
    "msh2_marker_vs_effector_hallmark_delta",
    10,
    6
  )

  # 4. Dotplot selected co-stimulatory, effector, and checkpoint genes in Vd1 marker groups.
  marker_gene_dotplot <- plot_marker_gene_dotplot(all_seurat_celltype_vd1, vd1_marker_genes)

  if (!is.null(marker_gene_dotplot)) {
    save_plot(marker_gene_dotplot, "msh2_marker_vd1_gene_dotplot", 12,
      max(8, length(vd1_marker_genes) * .25 + 3), overwrite = force_msh2_plot, fit = FALSE)
  }

  effector_gene_heatmap <- plot_marker_effector_gene_heatmap(all_seurat_celltype_vd1, vd1_effector_activation_genes)

  if (!is.null(effector_gene_heatmap)) {
    save_plot(effector_gene_heatmap, "msh2_marker_effector_gene_heatmap", 8, 6, overwrite = force_msh2_plot)
  }
}

# Execute this step with the settings above.
set.seed(downstream_seed)
run_downstream_step("11_MSH2", envir = environment())
