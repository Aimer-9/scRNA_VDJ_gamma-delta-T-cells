# R version 4.5.2 (2025-10-31)
# Step 2: read step-1 checkpoints, score doublets before receptor selection,
# apply mitochondrial-RNA and TRD/TRG filters, and prepare retained cells for cluster analysis.
# Doublet predictions are recorded; this script does not remove predicted
# doublets or apply hard cutoffs to nFeature_RNA, nCount_RNA, or percent.ribo.
rm(list = ls())
setwd("/path/to/project")
suppressPackageStartupMessages({
library(Seurat)
library(SeuratExtend)
library(scDblFinder)
library(readxl)
library(tidyverse)
library(patchwork)
library(ggpubr)
library(gplots)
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
load_downstream_step("02_DataClean", downstream_lib_dir, envir = environment())

# Editable parameters: review paths, thresholds, marker panels and reuse flags.
# Use the same seed across related steps; the environment can override its default.
downstream_seed <- as.integer(Sys.getenv("TCR_RANDOM_SEED", "1234"))
# Paths are relative to the run directory. RDS inputs and the original-count
# CSV must come from the same step-1 dataset.
metadata_file <- "config/samples.csv"

cellranger_dir <- "/path/to/cellranger/output"

rds_dir <- "rds"

figure_dir <- file.path("figures", "2_DataClean")

table_dir <- "table"

filter_stats_file <- file.path(table_dir, "2_DataClean_filter_stats_by_sample.csv")

percent_mt_removed_cells_csv <- file.path(table_dir, "2_DataClean_percent_mt_removed_cells.csv")

# Audit CSVs: per-cell decisions, per-sample summaries, filtering outcomes,
# binned chain combinations, and exact chain-count combinations.
doublet_audit_paths <- file.path(table_dir, paste0("2_DataClean_doublet_receptor_",
  c("cells", "samples", "outcomes", "combinations", "exact_counts"), ".csv"))

vdj_annotation_rds <- file.path(rds_dir, "All_VDJ_annotation_filtered.rds")

vdj_stat_rds <- file.path(rds_dir, "VDJ_annotation_stat.rds")

seurat_before_filtering_rds <- file.path(rds_dir, "all_seurat_before_filtering.rds")

seurat_filtered_rds <- file.path(rds_dir, "all_seurat_2.rds")

# Shared helpers provide palettes, the fixed downstream_seed, TCR exclusion,
# figure export, and filtering statistics. The diagnostics helper adds score/
# chain-count tables and plots.
# Reapply the configured sample exclusion; step 1 records its original counts.
excluded_sample_id <- c("Blank-2")

# These RNA QC features are visualized; only percent.mt has a hard cutoff.
qc_features <- c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo")

# Keep exactly 20%; remove higher values and missing/nonfinite measurements.
max_percent_mt <- 20

# TRGC expression comparison after mitochondrial and receptor-presence QC.
trgc_features <- c("TRGC1", "TRGC2")
trgc_comparison_groups <- c("AB3", "PAN")

# Also export a matched PCA/UMAP sensitivity analysis retaining TCR variable genes.
compare_tcr_pca <- TRUE

# Inclusive receptor limits: retain at most this many productive contigs of
# each chain. These counts are contig counts, not distinct paired clonotypes.
max_trd_chains <- 2

max_trg_chains <- 2

# Number of dominant CDR3 sequences inspected in contamination diagnostics.
top_cdr3_n <- 100

# PCA components used by the final unintegrated UMAP.
umap_dims <- 1:20

noise_colors <- c("FALSE" = "blue", "TRUE" = "red")

chain_count_colors <- c(
  "0" = "lightblue",
  "1" = "lightgreen",
  "2" = "lightyellow",
  "3+" = "lightcoral"
)

# TRUE allows overwriting the final all_seurat_2.rds checkpoint.
force_data_clean <- FALSE

# TRUE redraws figures but still executes this script's calculations, including
# doublet scoring and PCA/UMAP. It is not a plotting-only checkpoint shortcut.
# Audit/filtering CSVs are written when the script body runs.
force_data_clean_plot <- TRUE

# Workflow: helpers share the parameters and intermediate data in this step scope.
run_02_DataClean <- function() {
  dir.create(rds_dir, showWarnings = FALSE)

  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  dir.create(table_dir, showWarnings = FALSE)

  if (output_files_exist(seurat_filtered_rds) && !step2_mt_cache_matches(filter_stats_file, max_percent_mt)) {
    message("[REBUILD] Existing step-2 checkpoint lacks the current mitochondrial QC policy.")
    force_data_clean <- TRUE
  }

  # Skip the script only when its data/tables exist and both force flags are FALSE.
  if (output_files_exist(seurat_filtered_rds) && output_files_exist(c(filter_stats_file, doublet_audit_paths, percent_mt_removed_cells_csv,
      file.path(rds_dir, "2_DataClean_before_TRD_TRG_filter_reductions.rds"),
      if (compare_tcr_pca) file.path(rds_dir, "2_DataClean_TCR_PCA_comparison.rds"))) && !force_data_clean && !force_data_clean_plot) {
    message("[SKIP] Existing filtered Seurat RDS: ", seurat_filtered_rds)
    if (file.exists(filter_stats_file))
      write_filter_stats(read.csv(filter_stats_file, stringsAsFactors = FALSE), filter_stats_file,
        save_plot = save_plot)
    quit(save = "no")
  } else if (output_files_exist(seurat_filtered_rds) && force_data_clean) {
    message("[FORCE] Rebuilding filtered Seurat RDS from current script settings: ", seurat_filtered_rds)
  } else if (output_files_exist(seurat_filtered_rds) && force_data_clean_plot) {
    message("[PLOT] Re-drawing 2_DataClean figures without forcing filtered Seurat RDS overwrite.")
  }

  # Keep raw sample IDs for matching. Display names are derived from condition
  # and timepoint; legacy Naive labels are normalized to Unexpanded.
  meta <- read.csv(metadata_file)

  meta$group <- factor(normalise_group_values(meta$group), levels = group_levels)

  meta$sample_name <- factor(
    paste0(meta$group, "_", meta$timepoint),
    levels = sample_name_levels
  )

  meta <- meta %>%
    filter(!sample_id %in% excluded_sample_id)

  # 0. Read compatible inputs and establish filtering-count denominators.
  all_annotation_filter <- readRDS(vdj_annotation_rds)

  annotation_stat <- readRDS(vdj_stat_rds)

  all_seurat <- readRDS(seurat_before_filtering_rds)

  # This reads table/1_ReadData_pre_exclusion_samples.csv. Cumulative retention
  # uses its original filtered-GEX counts, including excluded samples, throughout
  # steps 2 and 3. It does not reset the denominator to this RDS's cell counts.
  # A cached superset can be aligned using the current filtered GEX barcode files.
  # Missing cells or a changed baseline still require rebuilding step 1.
  original_sample_counts <- read_original_sample_counts(table_dir)

  alignment <- plan_step2_gex_alignment(all_seurat@meta.data, original_sample_counts, cellranger_dir)

  write.csv(alignment$samples, file.path(table_dir, "2_DataClean_checkpoint_alignment_samples.csv"), row.names = FALSE)

  write.csv(alignment$removed, file.path(table_dir, "2_DataClean_checkpoint_alignment_removed_cells.csv"), row.names = FALSE)

  if (alignment$repaired) {
    message("[ALIGN] Removing ", nrow(alignment$removed), " verified non-GEX cells from the cached input; original baseline unchanged.")
    all_seurat <- subset(all_seurat, cells = alignment$cells)
    all_annotation_filter <- all_annotation_filter[all_annotation_filter$barcode %in% alignment$cells, , drop = FALSE]
    annotation_stat <- annotation_stat[annotation_stat$barcode %in% alignment$cells, , drop = FALSE]
    # Persist corrected downstream results even when this run only requested redraws.
    force_data_clean <- TRUE
  }

  rm(alignment)

  filter_sample_reference <- all_seurat@meta.data[, c("orig.ident", "sample_name"), drop = FALSE]

  included_data <- filter_included_samples(all_seurat, all_annotation_filter, meta)

  # Global filtering stage 2 is the sample-inclusion recheck. Stage 1 belongs
  # to ReadData; mitochondrial QC and receptor filters are global stages 3–5.
  filter_stats <- list(filter_stats_by_sample(
    all_seurat, included_data$seurat,
    "sample_inclusion_recheck_step2",
    paste0("orig.ident in configured included sample_id AND sample_name in configured included sample_name; excluded_sample_ids={",
      paste(excluded_sample_id, collapse = ","), "}"),
    sample_reference = filter_sample_reference, stage_order = 2L,
    original_sample_counts = original_sample_counts
  ))

  all_seurat <- included_data$seurat

  all_annotation_filter <- included_data$annotation

  rm(included_data)

  # Score all included cells before receptor selection so excess-chain cells
  # remain available for the chain-count/doublet association analysis.
  # Join RNA count layers and construct a sparse SingleCellExperiment without
  # scaling a second full expression matrix. Detect doublets per sample because
  # cells from separate captures cannot form a captured doublet with each other.
  all_seurat_joined <- JoinLayers(all_seurat)

  doublet_counts <- SeuratObject::LayerData(all_seurat_joined, assay = "RNA", layer = "counts")

  doublet_input <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = doublet_counts),
    colData = all_seurat_joined@meta.data[colnames(doublet_counts), , drop = FALSE]
  )

  rm(all_seurat_joined, doublet_counts)

  # Use the same configured seed and a seeded serial backend on each execution.
  set.seed(downstream_seed)

  doublet_input <- scDblFinder(doublet_input, samples = "orig.ident",
    BPPARAM = BiocParallel::SerialParam(RNGseed = downstream_seed))

  all_seurat <- add_doublet_metadata(all_seurat,
    as.data.frame(SummarizedExperiment::colData(doublet_input)))

  rm(doublet_input)

  gc()

  # Evaluate receptor decisions without removing cells yet. Sample-level rates
  # use all scored cells; exact counts stay in CSVs, while plots pool counts >=3.
  # Score/count Spearman correlations describe within-sample associations.
  doublet_receptor_audit <- make_doublet_receptor_audit(all_seurat@meta.data, max_trd_chains, max_trg_chains)

  doublet_receptor_summaries <- summarise_doublet_receptor_audit(doublet_receptor_audit)

  write_csv(doublet_receptor_audit, file.path(table_dir, "2_DataClean_doublet_receptor_cells.csv"))

  for (name in names(doublet_receptor_summaries)) {
    write_csv(doublet_receptor_summaries[[name]],
      file.path(table_dir, paste0("2_DataClean_doublet_receptor_", name, ".csv")))
  }

  doublet_receptor_plots <- plot_doublet_receptor_diagnostics(doublet_receptor_audit, doublet_receptor_summaries)

  n_diagnostic_samples <- dplyr::n_distinct(doublet_receptor_audit$sample_id)

  save_plot(doublet_receptor_plots$distributions, "doublet_score_by_TRD_TRG_count",
    22, max(8, ceiling(n_diagnostic_samples * 2 / 6) * 3.2), overwrite = force_data_clean_plot, fit = FALSE)

  save_plot(doublet_receptor_plots$grid, "TRD_TRG_doublet_score_heatmap",
    18, max(8, ceiling(n_diagnostic_samples / 4) * 4), overwrite = force_data_clean_plot, fit = FALSE)

  save_plot(doublet_receptor_plots$outcomes, "doublet_receptor_filter_outcomes",
    24, 8, overwrite = force_data_clean_plot, fit = FALSE)

  rm(doublet_receptor_audit, doublet_receptor_summaries, doublet_receptor_plots)

  # 1. Visualize all included cells before mitochondrial and receptor selection.
  # Plot QC before selection so the distribution of removed cells is visible.
  qc_violin_plot_before_trdg_filter <- plot_qc_violin(
    all_seurat,
    "QC Metrics (Before mitochondrial and TRD/TRG filtering)"
  ) &
    theme(legend.position = "none")

  save_plot(
    qc_violin_plot_before_trdg_filter,
    "QC_metrics_violin_plot_before_TRD_TRG_filter",
    9.69,
    6.27,
    overwrite = force_data_clean_plot
  )

  # Mitochondrial QC precedes both receptor filters. Keep metadata only for
  # before/after counts, avoiding a second retained copy of the full RNA object.
  mt_plan <- percent_mt_filter_plan(all_seurat@meta.data, max_percent_mt)

  write.csv(mt_plan$removed, percent_mt_removed_cells_csv, row.names = FALSE)

  if (!length(mt_plan$cells)) stop("No cells pass mitochondrial QC; inspect the percent.mt removal audit.", call. = FALSE)

  mt_before <- all_seurat@meta.data

  all_seurat <- subset(all_seurat, cells = mt_plan$cells)

  filter_stats[[length(filter_stats) + 1L]] <- filter_stats_by_sample(
    mt_before, all_seurat, "percent_mt_cutoff",
    paste0("is.finite(percent.mt) & percent.mt <= ", max_percent_mt),
    sample_reference = filter_sample_reference, stage_order = 3L,
    numerical_thresholds = c(percent_mt_lte = max_percent_mt),
    original_sample_counts = original_sample_counts)

  all_annotation_filter <- all_annotation_filter[all_annotation_filter$barcode %in% mt_plan$cells, , drop = FALSE]

  annotation_stat <- annotation_stat[annotation_stat$barcode %in% mt_plan$cells, , drop = FALSE]

  rm(mt_before, mt_plan)

  qc_violin_plot_after_mt <- plot_qc_violin(all_seurat,
    paste0("QC Metrics (percent.mt <= ", max_percent_mt, "%; before receptor filtering)")) &
    theme(legend.position = "none")

  save_plot(qc_violin_plot_after_mt, "QC_metrics_violin_plot_after_percent_mt_filter", 9.69, 6.27,
    overwrite = force_data_clean_plot)

  # 2. Require at least one productive TRD or TRG contig after mitochondrial QC.
  # Either chain is sufficient; complete pairing is not required.
  # After mitochondrial QC, before both receptor-presence and chain-count rules.
  doublet_umap_score_limits <- save_before_receptor_doublet_umap(
    all_seurat, umap_dims, downstream_seed, table_dir, rds_dir, save_plot,
    overwrite = force_data_clean_plot)

  gc()

  all_seurat_1 <- subset(all_seurat, trd > 0 | trg > 0)

  # Compare TRGC expression after mitochondrial QC and receptor-presence filtering,
  # before excluding excessive TRD/TRG chain counts. Zero expression is retained.
  pan_ab3_trgc_violin <- plot_pan_ab3_trgc_violin(all_seurat_1, max_percent_mt = max_percent_mt,
    features = trgc_features, comparison_groups = trgc_comparison_groups)
  save_plot(pan_ab3_trgc_violin, "pan_ab3_TRGC1_TRGC2_expression_violin", 9, 4,
    overwrite = force_data_clean_plot)
  rm(pan_ab3_trgc_violin)

  filter_stats[[length(filter_stats) + 1L]] <- filter_stats_by_sample(
    all_seurat, all_seurat_1, "require_TRD_or_TRG", "trd > 0 | trg > 0",
    sample_reference = filter_sample_reference, stage_order = 4L,
    numerical_thresholds = c(trd_gt = 0, trg_gt = 0),
    original_sample_counts = original_sample_counts
  )

  # plot violn plot to show cells filtered with standard 1
  qc_violin_plot_filter1 <- plot_qc_violin(
    all_seurat_1,
    "QC Metrics Violin Plot (Filtered: TRD>0 | TRG>0)"
  )

  save_plot(qc_violin_plot_filter1, "QC_metrics_violin_plot_after_filter1", 8, 6, overwrite = force_data_clean_plot)

  # 3. Inspect excess-chain cells before applying the configured contig limits.
  # Extra chains can reflect multiplets, contamination, or ambiguous recovery;
  # chain count alone is not the same as the scDblFinder doublet classification.

  # 2.1.1 stat TRD/TRG chain count in single cell
  all_annotation_included1 <- all_annotation_filter %>%
    filter(barcode %in% all_seurat_1@meta.data$barcode)

  annotation_stat <-
    summarise_chain_counts(all_annotation_included1)

  # quick check stat data
  chain_count_balloon_trd <- table(annotation_stat$trd, annotation_stat$sample_name) %>%
    balloonplot(ylab = "Sample Name", xlab = "TRD Count")

  chain_count_balloon_trg <- table(annotation_stat$trg, annotation_stat$sample_name) %>%
    balloonplot(ylab = "Sample Name", xlab = "TRG Count")

  # most cells have only 1 TRD
  # except many AB3 cells present 0 TRG, most cells also have only 1 TRG
  # TRG has less limited allelic exclusion than TRD found in researches
  # cutoff setting 1 or 2 need further thoughts
  # if possible, removing contaminant cdr3 could increase data quality
  # let cells contatminated recovered.

  # 2.1.2 assume cdr3s in cells with > 2 TRD/G marked with possible noise source
  # figure out where the noise is from
  noise_barcodes <- get_noise_barcodes(annotation_stat)

  obviously_noise_barcode_trd <- noise_barcodes$trd

  obviously_noise_barcode_trg <- noise_barcodes$trg

  noise_trd_pool <- get_noise_cdr3_pool(
    all_annotation_included1,
    obviously_noise_barcode_trd,
    "TRD"
  )

  noise_trd_pool %>% length()

  all_annotation_included1 %>%
    filter(chain == "TRD") %>%
    pull(cdr3) %>%
    unique() %>%
    length()

  noise_trg_pool <- get_noise_cdr3_pool(
    all_annotation_included1,
    obviously_noise_barcode_trg,
    "TRG"
  )

  noise_trg_pool %>% length()

  all_annotation_included1 %>%
    filter(chain == "TRG") %>%
    pull(cdr3) %>%
    unique() %>%
    length()

  noise_marked_trd <- plot_noise_cdr3(
    all_annotation_included1, "TRD", noise_trd_pool, "none"
  )

  noise_marked_trg <- plot_noise_cdr3(
    all_annotation_included1, "TRG", noise_trg_pool, "bottom"
  )

  noise_marked_plot <- noise_marked_trd + noise_marked_trg +
    plot_layout(guides = "collect") +
    plot_annotation(title = "TRD and TRG CDR3 noise marking") &
    theme(legend.position = "bottom")

  save_plot(
    noise_marked_plot,
    "noise_cdr3_marked_plot",
    20,
    18,
    overwrite = force_data_clean_plot,
    fit = FALSE
  )

  # it shows noise cdr3s are usually highly frequent cdr3 in each sample.
  # it makes sense but also makes it difficult to distinguish from normal cdr3.
  # it is also doubtful that cells with only 1 high-frequent cdr3 are true or not

  # 2.1.3 check top100 frequency cdr3s' umis in cells with 2 more TRD/G
  # if noise cdr3s have lower umis than true cdr3, it makes easier to denoise
  top_cdr3_samples <- summarise_cdr3_by_sample(
    all_annotation_included1,
    count_col = "total_umis"
  ) %>%
    group_by(sample_name, chain) %>%
    slice_head(n = top_cdr3_n) %>%
    ungroup() %>%
    mutate(pair = paste0(sample_name, "_", cdr3))

  all_annotation_included_unfiltered <- all_annotation_included1 %>%
    filter(barcode %in% c(
      obviously_noise_barcode_trd,
      obviously_noise_barcode_trg
    )) %>%
    group_by(sample_name, chain) %>%
    mutate(
      cdr3_top = ifelse(paste0(sample_name, "_", cdr3) %in%
        top_cdr3_samples$pair,
        TRUE, FALSE
      )
    )

  # boxplot and compare with wilcox test
  boxplot_umi_cdr3_top_plots <- all_annotation_included_unfiltered %>%
    ungroup() %>%
    group_split(group, .keep = TRUE) %>%
    lapply(function(group_data) {
      group_data %>%
        ggplot(aes(x = cdr3_top, y = umis, color = cdr3_top)) +
        geom_boxplot() +
        facet_grid(chain ~ sample_name, scales = "free") +
        theme_test() +
        stat_compare_means(
          label = "p.signif",
          comparisons = list(c("FALSE", "TRUE")),
          size = 4.23
        ) +
        theme(
          axis.title.x = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          strip.background.x = element_blank(),
          strip.background.y = element_blank(),
          strip.text.x = element_text(size = 12),
          strip.text.y = element_blank(),
          legend.position = "bottom"
        ) +
        scale_color_manual(values = noise_colors) +
        labs(color = "Is Top100 CDR3", title = paste("UMIs by CDR3 rank:", unique(group_data$group))) +
        xlab("")
    })

  if (length(boxplot_umi_cdr3_top_plots)) {
    boxplot_columns <- min(2L, length(boxplot_umi_cdr3_top_plots))
    boxplot_umi_cdr3_top_plot <- wrap_plots(
      boxplot_umi_cdr3_top_plots,
      ncol = boxplot_columns,
      guides = "collect"
    ) & theme(legend.position = "bottom")
    save_plot(
      boxplot_umi_cdr3_top_plot,
      "boxplot_umi_cdr3_top",
      22 * boxplot_columns,
      8 * ceiling(length(boxplot_umi_cdr3_top_plots) / boxplot_columns),
      overwrite = force_data_clean_plot,
      fit = FALSE
    )
  }

  # sad
  # 1. contaminant cdr3s are usually top frequency cdr3s in each samples.
  # 2. contaminant cdr3s are not consistently with lower umis in noise cells.
  # it seems impossible to denoise.
  # Or just remove TRD > 2 cells or TRG > 2 cells
  # well.

  # 2.1.4 check proportion of cells to be removed
  annotation_stat_2 <- annotation_stat %>%
    mutate(
      trd = ifelse(trd > max_trd_chains, "3+", as.character(trd)),
      trg = ifelse(trg > max_trg_chains, "3+", as.character(trg))
    ) %>%
    group_by(sample_name, trd, trg) %>%
    tally()

  annotation_stat_2_trd <- annotation_stat_2 %>%
    ggplot(aes(x = sample_name, y = n, fill = trd)) +
    geom_col(position = "fill") +
    theme_test() +
    theme(
      axis.title.x = element_blank(),
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
      axis.title.y = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank()
    ) +
    labs(fill = "TRD count", title = NULL) +
    ylab("Proportion of cells") +
    scale_fill_manual(values = chain_count_colors)

  annotation_stat_2_trg <- annotation_stat_2 %>%
    ggplot(aes(x = sample_name, y = n, fill = trg)) +
    geom_col(position = "fill") +
    theme_test() +
    theme(
      axis.title.x = element_blank(),
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)
    ) +
    labs(fill = "TRG count", title = NULL) +
    ylab("Proportion of cells") +
    scale_fill_manual(values = chain_count_colors)

  annotation_plot_nTRDG <- annotation_stat_2_trd / annotation_stat_2_trg +
    plot_annotation(title = NULL) +
    plot_layout(guides = "collect")

  save_plot(annotation_plot_nTRDG, "annotation_plot_nTRDG", 12, 8, overwrite = force_data_clean_plot)

  # Apply inclusive maxima to both chains. With the default value 2, cells with
  # exactly two TRD/TRG contigs remain; three or more of either chain are removed.
  all_seurat_2 <- subset(all_seurat_1, trd <= max_trd_chains & trg <= max_trg_chains)

  filter_stats[[length(filter_stats) + 1L]] <- filter_stats_by_sample(
    all_seurat_1, all_seurat_2, "limit_TRD_TRG_chains",
    paste0("trd <= ", max_trd_chains, " & trg <= ", max_trg_chains),
    sample_reference = filter_sample_reference, stage_order = 5L,
    numerical_thresholds = c(trd_lte = max_trd_chains, trg_lte = max_trg_chains),
    original_sample_counts = original_sample_counts
  )

  # cell number
  all_seurat %>% dim()

  all_seurat_1 %>% dim()

  all_seurat_2 %>% dim()

  qc_violin_plot_filtered <- plot_qc_violin(
    all_seurat_2,
    "QC Metrics Violin Plot Filtered"
  )

  save_plot(qc_violin_plot_filtered, "qc_violin_plot_filtered", 12, 8, overwrite = force_data_clean_plot)

  # Filtering is complete; retaining both parent Seurat objects here more than
  # doubles peak memory during normalization and scaling of the filtered object.
  rm(all_seurat, all_seurat_1)

  gc()

  # 4. Normalize retained cells; doublet metadata was computed before filtering.
  all_seurat_2 <- NormalizeData(all_seurat_2)

  all_seurat_2 <- FindVariableFeatures(all_seurat_2)

  # Exclude the versioned TCR gene set from variable features and PCA only.
  # Retain receptor-gene counts/normalized expression for marker visualization.
  all_seurat_2 <- exclude_tcr_variable_features(all_seurat_2, stage = "step2_retained_cells", audit_dir = table_dir)

  all_seurat_2 <- ScaleData(all_seurat_2, features = VariableFeatures(all_seurat_2))

  # The final UMAP contains receptor-filtered cells. Its doublet scores were
  # estimated on the larger pre-receptor-filter set, not recomputed on this subset.
  all_seurat_2 <- RunPCA(all_seurat_2, features = VariableFeatures(all_seurat_2), seed.use = downstream_seed)

  ElbowPlot(all_seurat_2, ndims = 30)

  all_seurat_2 <- RunUMAP(all_seurat_2,
    seed.use = downstream_seed,
    dims = umap_dims,
    reduction = "pca",
    reduction.name = "umap.unintegrated"
  )

  # Class and score use the same color scales as the before-filter figure.
  umap_doublet <- make_doublet_umap(all_seurat_2,
    "After TRD/TRG receptor filtering", doublet_umap_score_limits)

  save_plot(umap_doublet, "umap_doublet_after_TRD_TRG_filter", 12, 8,
    overwrite = force_data_clean_plot, fit = FALSE)

  # Preserve the original basename for existing reports.
  save_plot(umap_doublet, "umap_doublet", 12, 8,
    overwrite = force_data_clean_plot, fit = FALSE)

  if (compare_tcr_pca) write_tcr_pca_comparison(all_seurat_2, umap_dims, downstream_seed,
    rds_dir, table_dir, save_plot)

  # Save the retained object for step 3. The helper keeps an existing RDS unless
  # force_data_clean is TRUE. Write stage-wise counts and refresh the combined
  # filtering CSV, preserving the original sample denominator.
  all_seurat_2@misc$data_clean_thresholds <- list(max_percent_mt = max_percent_mt, inclusive = TRUE)

  save_rds_if_missing(all_seurat_2, seurat_filtered_rds, "filtered Seurat RDS", overwrite = force_data_clean)

  write_filter_stats(dplyr::bind_rows(filter_stats), filter_stats_file, save_plot = save_plot)
}

# Execute this step with the settings above.
set.seed(downstream_seed)
run_downstream_step("02_DataClean", envir = environment())
