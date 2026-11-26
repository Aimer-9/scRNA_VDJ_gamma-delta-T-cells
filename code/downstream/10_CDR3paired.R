# R version 4.5.2 (2025-10-31)
rm(list = ls())
setwd("/path/to/project")
suppressPackageStartupMessages({
library(Seurat)
library(SeuratExtend)
library(clusterProfiler)
library(tidyverse)
library(gplots)
library(ggpubr)
library(patchwork)
library(RColorBrewer)
library(ggsci)
library(monocle3)
library(SeuratWrappers)
library(ComplexHeatmap)
library(circlize)
library(msigdbr)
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
load_downstream_step("10_CDR3paired", downstream_lib_dir, envir = environment())

# Editable parameters: review paths, thresholds, marker panels and reuse flags.
# Use the same seed across related steps; the environment can override its default.
downstream_seed <- as.integer(Sys.getenv("TCR_RANDOM_SEED", "1234"))
rds_dir <- "rds"

figure_dir <- file.path("figures", "10_CDR3paired")

table_dir <- "table"

# Companion heatmaps summarize AUCell per sample/population; sparse columns
# remain in audit tables but are omitted from the plotted sample-level matrix.
hallmark_pseudobulk_min_cells <- 20L

seurat_celltype_rds <- file.path(rds_dir, "all_seurat_celltype.rds")

paired_cdr3_rds <- file.path(rds_dir, "barcode_trgd_paired.rds")

pair_rank_metadata_rds <- file.path(rds_dir, "trdg_pair_rank_metadata.rds")

toprank_cells_rds <- file.path(rds_dir, "all_seurat_celltype_toprank_cells.rds")

graph_test_rds <- file.path(rds_dir, "pr_graph_test_res_toprank.rds")

toprank_vd2_pairs_csv <- file.path(table_dir, "toprank_vd2_trdg_pairs_for_monocle3.csv")

trdg_clone_dispersion_csv <- file.path(table_dir, "trdg_clone_dispersion_metrics.csv")

trdg_pair_rank_metadata_csv <- file.path(table_dir, "trdg_pair_rank_metadata.csv")

top_rank_n <- 10

toprank_target_cells <- 5000

# Keep FALSE for normal checkpointed runs. Set TRUE after changing ranking
# rules, top-pair selection, or figure definitions so metadata caches and plots
# are rebuilt from the current paired CDR3 table.
force_ranked_rds <- FALSE

# Redraw figures/heatmaps without forcing rank metadata, selected-cell
# metadata, or graph-test RDS caches to be rebuilt.
force_ranked_plot <- TRUE

excluded_shared_pair_groups <- c("AB3")

# Top clone labels are exact paired TRD+TRG clonotypes. A ranked clone must be
# observed in all main comparison groups. Blank and MSH2 may also contain that
# same pair, but pairs found only in Blank or MSH2 are treated as background.
required_top_clone_groups <- c("Unexpanded", "ZOL", "PAN")

trajectory_root_cell_type <- "Memory Vd2"

min_cells_per_gene_for_graph_test <- 10

graph_test_core_fraction <- 0.7

colors_rank_pair <- c(brewer.pal(12, "Set3"), brewer.pal(8, "Set2"))

vd2_hallmark_pathways <- c(
  "HALLMARK_P53_PATHWAY",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_HYPOXIA",
  "HALLMARK_INTERFERON_ALPHA_RESPONSE",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_WNT_BETA_CATENIN_SIGNALING",
  "HALLMARK_IL6_JAK_STAT3_SIGNALING",
  "HALLMARK_INFLAMMATORY_RESPONSE",
  "HALLMARK_MTORC1_SIGNALING",
  "HALLMARK_FATTY_ACID_METABOLISM",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "HALLMARK_MITOTIC_SPINDLE"
)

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
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "HALLMARK_MITOTIC_SPINDLE"
)

# Workflow: helpers share the parameters and intermediate data in this step scope.
run_10_CDR3paired <- function() {
  dir.create(rds_dir, showWarnings = FALSE)

  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  dir.create(table_dir, showWarnings = FALSE)

  # 1. Read annotated cells and paired productive TRD/TRG CDR3 records.
  all_seurat_celltype <- read_rds_checked(seurat_celltype_rds, "annotated Seurat RDS")

  # Normalize metadata levels early so joins, plots, and heatmap split order are
  # consistent with the rest of the downstream analysis.
  all_seurat_celltype <- normalise_metadata_levels(all_seurat_celltype)

  barcode_trgd_paired <- read_rds_checked(paired_cdr3_rds, "paired TRD/TRG CDR3 RDS") %>%
    mutate(
      group = factor(normalise_group_values(group), levels = group_levels),
      sample_name = factor(normalise_sample_name_values(sample_name), levels = sample_name_levels),
      cell_type = factor(cell_type, levels = cell_type_levels)
    )

  # 2. Rank single-cell exact TRD+TRG pairs and add paired-clone rank metadata.
  barcode_paired_single_all <- get_single_pair_records(barcode_trgd_paired)

  barcode_paired_ranked <- rank_paired_clones(barcode_paired_single_all)

  # Rank metadata is saved separately from the Seurat object. Joining these few
  # columns in memory is much faster than repeatedly writing a full ranked Seurat
  # RDS after every ranking-rule change.
  pair_rank_metadata <- read_or_make_pair_rank_metadata(barcode_paired_ranked)

  all_seurat_celltype <- add_pair_rank_metadata(all_seurat_celltype, pair_rank_metadata)

  trdg_clone_dispersion <- calculate_trdg_clone_dispersion(all_seurat_celltype)

  write_csv_if_missing(
    trdg_clone_dispersion,
    trdg_clone_dispersion_csv,
    "TRD+TRG clone dispersion dictionary",
    overwrite = force_ranked_rds
  )

  plot_trdg_clone_dispersion_score <- plot_clone_dispersion_score(trdg_clone_dispersion)

  save_plot(
    plot_trdg_clone_dispersion_score,
    "trdg_clone_dispersion_score",
    8,
    5,
    overwrite = force_ranked_plot
  )

  plot_trdg_clone_dispersion_components <- plot_clone_dispersion_components(trdg_clone_dispersion)

  save_plot(
    plot_trdg_clone_dispersion_components,
    "trdg_clone_dispersion_components",
    8,
    4,
    overwrite = force_ranked_plot
  )

  # Pair-level clone burden by condition group and UMAP distribution of exact
  # paired TRD+TRG clone ranks.
  plot_rank_top10_proportion <- plot_top10_pair_proportion(all_seurat_celltype)

  save_plot(plot_rank_top10_proportion, "plot_rank_top10_proportion", 10, 2, overwrite = force_ranked_plot)

  # Complement the condition-level clone-burden plot with a clone-intrinsic view:
  # each bar is one ranked paired clone, and the stack shows which cell states
  # make up that clone.
  plot_rank_top10_celltype_proportion <- plot_top10_pair_celltype_proportion(all_seurat_celltype)

  save_plot(
    plot_rank_top10_celltype_proportion,
    "plot_rank_top10_celltype_proportion",
    10,
    5,
    overwrite = force_ranked_plot
  )

  plot_toprank_pair_clone_umap <- plot_top_pair_clone_umap(all_seurat_celltype)

  save_plot(plot_toprank_pair_clone_umap, "toprank_umap_TRDG_pair_clone", 8, 6, overwrite = force_ranked_plot)

  # 3. Select top-frequency Vd2 TRD/TRG pairs to about 5k cells and score cell
  # cycle. Only the selected cell metadata is cached; the Seurat subset is rebuilt
  # in memory from the main annotated object so expression/reduction data are not
  # written repeatedly.
  if (output_files_exist(toprank_cells_rds) && !force_ranked_rds) {
    message("[SKIP] Existing top-pair Vd2 cell metadata RDS: ", toprank_cells_rds)
    toprank_cell_metadata <- read_rds_checked(toprank_cells_rds, "top-pair Vd2 cell metadata RDS")
  } else {
    if (output_files_exist(toprank_cells_rds) && force_ranked_rds) {
      message("[FORCE] Rebuilding top-pair Vd2 cell metadata from current paired clone ranks: ", toprank_cells_rds)
    } else {
      message("[RUN] Building top-pair Vd2 cell metadata: ", toprank_cells_rds)
    }
    toprank_vd2_pairs <- choose_top_vd2_pairs(
      barcode_paired_ranked,
      target_cells = toprank_target_cells
    )
    write_csv_if_missing(
      toprank_vd2_pairs,
      toprank_vd2_pairs_csv,
      "top-pair Vd2 TRD/TRG table",
      overwrite = force_ranked_rds
    )
    message(
      "Selected ", nrow(toprank_vd2_pairs), " Vd2 TRD/TRG pairs covering ",
      max(toprank_vd2_pairs$cumulative_cells), " single-pair cells for Monocle3."
    )
    toprank_cell_metadata <- make_toprank_cell_metadata(all_seurat_celltype, toprank_vd2_pairs)
    save_rds_if_missing(
      toprank_cell_metadata,
      toprank_cells_rds,
      "top-pair Vd2 cell metadata RDS",
      overwrite = force_ranked_rds
    )
  }

  all_seurat_celltype_toprank <- subset_from_cell_metadata(all_seurat_celltype, toprank_cell_metadata)

  message("Monocle3 Vd2 top-pair Seurat subset cells: ", ncol(all_seurat_celltype_toprank))

  # The top-rank subset is rebuilt from cached cell metadata, so refresh clone
  # rank metadata after subsetting. This guarantees downstream clone heatmaps use
  # the current ranking rules.
  all_seurat_celltype_toprank <- add_pair_rank_metadata(all_seurat_celltype_toprank, pair_rank_metadata)

  # Cell-cycle scores are added after clone metadata refresh because Monocle3 and
  # later UMAP plots use the same top-rank object.
  all_seurat_celltype_toprank <- CellCycleScoring(all_seurat_celltype_toprank,
    s.features = cc.genes$s.genes,
    g2m.features = cc.genes$g2m.genes,
    set.ident = TRUE
  )

  plot_toprank_celltype <- plot_umap_cell_type(all_seurat_celltype_toprank)

  save_plot(plot_toprank_celltype, "toprank_umap_celltype", 8, 6, overwrite = force_ranked_plot)

  plot_toprank_subset_pair_clone_umap <- plot_top_pair_clone_umap(all_seurat_celltype_toprank)

  save_plot(
    plot_toprank_subset_pair_clone_umap,
    "toprank_subset_umap_TRDG_pair_clone",
    8,
    6,
    overwrite = force_ranked_plot
  )

  # 4. Hallmark heatmaps for top-pair Vd2, top clone groups, all Vd2, and all Vd1 cells.
  # This first heatmap keeps the older view: Hallmark pathways summarized by cell
  # type within the selected top-pair Vd2 subset.
  hallmark_heatmap_top_vd2_pairs <- make_hallmark_heatmap(
    all_seurat_celltype_toprank,
    vd2_hallmark_pathways, companion_name = "hallmark_heatmap_top_vd2_pairs"
  )

  save_heatmap(hallmark_heatmap_top_vd2_pairs, "hallmark_heatmap_top_vd2_pairs", 16, 10, overwrite = force_ranked_plot)

  # This heatmap is the paired-clone-focused view: cell type is the main
  # ComplexHeatmap column split/title, and compact R1-R10 clone labels are the
  # small columns inside each cell-type block.
  hallmark_heatmap_toprank_pair_clones <- make_top_pair_hallmark_heatmap(
    all_seurat_celltype_toprank,
    vd2_hallmark_pathways, companion_name = "hallmark_heatmap_toprank_TRDG_pair_clones"
  )

  save_heatmap(
    hallmark_heatmap_toprank_pair_clones,
    "hallmark_heatmap_toprank_TRDG_pair_clones",
    20,
    14,
    overwrite = force_ranked_plot
  )

  all_seurat_celltype_vd2 <- subset(all_seurat_celltype, str_detect(cell_type, "Vd2"))

  hallmark_heatmap_all_vd2 <- make_hallmark_heatmap(
    all_seurat_celltype_vd2,
    vd2_hallmark_pathways, companion_name = "hallmark_heatmap_all_vd2"
  )

  save_heatmap(hallmark_heatmap_all_vd2, "hallmark_heatmap_all_vd2", 16, 10, overwrite = force_ranked_plot)

  all_seurat_celltype_vd1 <- subset(all_seurat_celltype, str_detect(cell_type, "Vd1"))

  hallmark_heatmap_all_vd1 <- make_hallmark_heatmap(
    all_seurat_celltype_vd1,
    vd1_hallmark_pathways, companion_name = "hallmark_heatmap_all_vd1"
  )

  save_heatmap(hallmark_heatmap_all_vd1, "hallmark_heatmap_all_vd1", 16, 10, overwrite = force_ranked_plot)

  # 5. Monocle3 trajectory and cell-cycle UMAPs for top-frequency Vd2 TRD/TRG-pair cells.
  # Monocle3 uses the top-pair Vd2 subset rather than all cells to keep the
  # trajectory focused on recurrent Vd2 clonotypes and to keep graph learning
  # tractable.
  cds_toprank <- run_pseudotime(all_seurat_celltype_toprank)

  plot_umap_pseudotime <- plot_pseudotime_umap(cds_toprank)

  save_plot(plot_umap_pseudotime, "plot_umap_pseudotime", 7, 5, overwrite = force_ranked_plot)

  plot_umap_cellcycle <- plot_cell_cycle_umap(cds_toprank)

  save_plot(plot_umap_cellcycle, "plot_umap_cellcycle", 10, 8, overwrite = force_ranked_plot)

  # 8. Graph test, pseudotime heatmap, and Hallmark enrichment of gene modules.
  # graph_test depends on sf and system PROJ libraries. run_graph_test() returns
  # NULL instead of stopping when sf is unavailable, so upstream clone plots and
  # heatmaps are still produced in imperfect R environments.
  if (output_files_exist(graph_test_rds) && !force_ranked_rds) {
    message("[SKIP] Existing Monocle3 graph test RDS: ", graph_test_rds)
    pr_graph_test_res_toprank <- read_rds_checked(graph_test_rds, "Monocle3 graph test RDS")
  } else {
    if (output_files_exist(graph_test_rds) && force_ranked_rds) {
      message("[FORCE] Rebuilding Monocle3 graph test RDS: ", graph_test_rds)
    }
    pr_graph_test_res_toprank <- run_graph_test(cds_toprank)
    if (!is.null(pr_graph_test_res_toprank)) {
      save_rds_if_missing(
        pr_graph_test_res_toprank,
        graph_test_rds,
        "Monocle3 graph test RDS",
        overwrite = force_ranked_rds
      )
    }
  }

  pt_matrix <- make_pseudotime_heatmap_matrix(cds_toprank, pr_graph_test_res_toprank)

  if (is.null(pt_matrix)) {
    message("[SKIP] Pseudotime heatmap and Hallmark enrichment because graph_test output is unavailable.")
  } else {
    # The pseudotime heatmap clusters graph-test genes, then each gene module is
    # interpreted with Hallmark enrichment. Currently only module 3 is plotted
    # because that was the biologically inspected module in the original analysis.
    pseudotime_heatmap <- make_pseudotime_heatmap(pt_matrix)
    save_heatmap(pseudotime_heatmap, "pseudotime_heatmap", 10, 8, overwrite = force_ranked_plot)

    drawn_pseudotime_heatmap <- draw(pseudotime_heatmap)
    row_dendrogram <- row_dend(drawn_pseudotime_heatmap)
    hallmark_term2gene <- make_hallmark_term2gene()
    hallmark_enrichment_list <- lapply(row_dendrogram, function(dendrogram) {
      dendrogram %>%
        as.hclust() %>%
        cutree(h = 1) %>%
        names() %>%
        run_hallmark_enrich(hallmark_term2gene)
    })
    plot_hallmark_module_3 <- plot_hallmark_enrichment(hallmark_enrichment_list[[3]])
    if (is.null(plot_hallmark_module_3)) {
      message("[SKIP] Hallmark enrichment plot for cluster 3 has no enriched terms.")
    } else {
      plot_hallmark_module_3 <- plot_hallmark_module_3 +
        ggtitle("Hallmark Enrichment for Cluster 3")
      save_plot(plot_hallmark_module_3, "hallmark_enrichment_cluster_3", 8, 5, overwrite = force_ranked_plot)
    }
  }

  # 6. Hallmark heatmap across top-ranked cell types.
  # Final compact summary of Hallmark programs by cell type in the same top-pair
  # Vd2 subset. This complements the clone x cell-type split heatmaps above.
  all_seurat_celltype_toprank <- GeneSetAnalysis(all_seurat_celltype_toprank,
    genesets = hall50$human
  )

  save_hallmark_pseudobulk(all_seurat_celltype_toprank@misc$AUCell$genesets,
    all_seurat_celltype_toprank, "all_seurat_celltype_toprank_heatmap_hallmark",
    pathways = vd2_hallmark_pathways, min_cells = hallmark_pseudobulk_min_cells,
    overwrite = force_ranked_plot)

  toprank_stats <- CalcStats(
    all_seurat_celltype_toprank@misc$AUCell$genesets,
    f = all_seurat_celltype_toprank$cell_type
  )

  toprank_display_stats <- toprank_stats[vd2_hallmark_pathways, , drop = FALSE]
  rownames(toprank_display_stats) <- format_hallmark_pathway_labels(rownames(toprank_display_stats))
  all_seurat_celltype_toprank_heatmap_hallmark <- SeuratExtend::Heatmap(
    toprank_display_stats, lab_fill = "zscore") +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
      axis.text.x.bottom = element_text(angle = 90, hjust = 1, vjust = 0.5)
    )

  save_heatmap(
    all_seurat_celltype_toprank_heatmap_hallmark,
    "all_seurat_celltype_toprank_heatmap_hallmark",
    16,
    10,
    overwrite = force_ranked_plot
  )
}

# Execute this step with the settings above.
set.seed(downstream_seed)
run_downstream_step("10_CDR3paired", envir = environment())
