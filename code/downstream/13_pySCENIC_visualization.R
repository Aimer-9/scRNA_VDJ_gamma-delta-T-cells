#!/usr/bin/env Rscript

# Visualize pySCENIC regulon activity from auc_mtx.loom.
#
# This script is intentionally separate from 12_pySCENIC.sh because the
# pySCENIC analysis runs in a pinned Python environment, while visualization
# uses the project's R/Seurat environment.
#
# Required inputs:
#   1. pyscenic_10k/auc_mtx.loom
#      Produced by the pySCENIC AUCell step. The loom must contain:
#        /col_attrs/CellID
#        /col_attrs/RegulonsAUC
#   2. rds/all_seurat_celltype.rds
#      Supplies metadata groups and the existing UMAP coordinates.
#
# Default command:
#   Rscript code/downstream/13_pySCENIC_visualization.R
#
# Explicit command:
#   Rscript code/downstream/13_pySCENIC_visualization.R \
#     --project-dir /path/to/project \
#     --auc-loom pyscenic_10k/auc_mtx.loom \
#     --seurat-rds rds/all_seurat_celltype.rds \
#     --group-by cell_type \
#     --reduction umap.unintegrated \
#     --n-top-regulons 30 \
#
# Analysis performed:
#   1. Validate and read the AUCell loom into a regulons-by-cells matrix.
#   2. Align loom CellID values with Seurat cell names. Cells absent from
#      either input are dropped; no positional matching is used.
#   3. Calculate mean regulon AUC for each metadata group.
#   4. Standardize each regulon across groups and rank regulons by the range
#      of their group z-scores. A large range identifies regulons that vary
#      strongly between the selected cell groups.
#   5. Draw:
#        - grouped z-score heatmap for the top regulons;
#        - dot plot where color is mean AUC and size is the percentage of
#          cells above that regulon's global median AUC;
#
# Outputs:
#   figures/13_pySCENIC_visualization/pyscenic_regulon_activity_heatmap_by_<group>.{png,pdf,svg}
#   figures/13_pySCENIC_visualization/pyscenic_regulon_activity_dotplot_by_<group>.{png,pdf,svg}
#   figures/13_pySCENIC_visualization/pyscenic_curated_tf_heatmap.{png,pdf,svg}
#   figures/13_pySCENIC_visualization/pyscenic_vd2_effector_regulon_dotplot.{png,pdf,svg}
#   figures/13_pySCENIC_visualization/pyscenic_zol_foxp3_vd2_function_gene_heatmap.{png,pdf,svg}
#   figures/13_pySCENIC_visualization/pyscenic_zol_foxp3_vd2_function_gene_dotplot.{png,pdf,svg}
#   figures/13_pySCENIC_visualization/pyscenic_sox4_target_expression_heatmap.{png,pdf,svg}
#   figures/13_pySCENIC_visualization/pyscenic_four_tf_*.{png,pdf,svg}
#   table/pyscenic/pyscenic_four_tf_*.csv
#   Methods and parameters: docs/pyscenic_tf_function_comparison.md
#   table/pyscenic/pyscenic_regulon_activity_by_group.csv
#   table/pyscenic/pyscenic_selected_regulons.txt
#   table/pyscenic/pyscenic_curated_tf_interpretation.csv
#   table/pyscenic/pyscenic_vd2_effector_regulon_delta.csv
#   table/pyscenic/pyscenic_zol_foxp3_vd2_function_gene_summary.csv
#   table/pyscenic/pyscenic_zol_foxp3_vd2_function_gene_delta.csv
#   table/pyscenic/pyscenic_sox4_target_associations.csv
#   rds/pyscenic_visualization_result.rds
#
# Existing PNG/PDF/RDS outputs are reused by default. Pass --overwrite after
# changing grouping, regulon counts, or source inputs. Pass --overwrite-plots
# to redraw figures without overwriting the cached result RDS.
suppressPackageStartupMessages({
  library(hdf5r)
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})
options(stringsAsFactors = FALSE)

# Load shared utilities and helpers for this step only (no analysis runs here).
downstream_lib_candidates <- c("lib", "code/downstream/lib",
  file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])), "lib"))
downstream_lib_dir <- downstream_lib_candidates[file.exists(file.path(downstream_lib_candidates, "load_step.R"))][1]
if (is.na(downstream_lib_dir)) stop("Cannot find downstream lib/load_step.R; run through scripts/run_downstream.sh or keep lib/ beside the step scripts.")
source(file.path(downstream_lib_dir, "load_step.R"), local = environment())
load_downstream_step("13_pySCENIC_visualization", downstream_lib_dir, envir = environment())

# Editable parameters: review paths, thresholds, marker panels and reuse flags.
# Use the same seed across related steps; the environment can override its default.
downstream_seed <- as.integer(Sys.getenv("TCR_RANDOM_SEED", "1234"))
force_pyscenic_visualization <- FALSE

force_pyscenic_visualization_plot <- TRUE

# Four-TF functional comparison; extend Hallmark with local GO/Reactome GMT files.
tf_function_enabled <- TRUE
tf_function_tfs <- c("NFATC1", "NR3C1", "IRF1", "TFDP1")
# NULL uses installed SeuratExtend Hallmark sets; or supply a named gene-symbol list.
tf_function_gene_sets <- NULL
tf_function_gmt_files <- character()
tf_function_min_cells <- 20L
tf_function_min_genes <- 10L
tf_function_min_samples <- 4L
tf_function_chunk_cells <- 250L
tf_function_auc_fraction <- .05
tf_function_max_pathways <- 20L

vd2_effector_compare_states <- c(
  "ZOL Effector Vd2",
  "ZOL FOXP3+ Vd2",
  "PAN Effector Vd2"
)

vd2_effector_curated_tfs <- c(
  "IRF1", "FOXP3", "NR3C1", "NFATC1", "NFATC3", "GABPB1",
  "TFEB", "XBP1", "CEBPB", "TFDP1", "STAT3"
)

zol_foxp3_vd2_states <- c(
  "Memory Vd2",
  "Pre-activated Vd2",
  "ZOL FOXP3+ Vd2",
  "ZOL Effector Vd2",
  "PAN Effector Vd2"
)

zol_foxp3_function_gene_sets <- list(
  "FOXP3 regulatory program" = c(
    "FOXP3", "IL2RA", "CTLA4", "TIGIT", "IKZF2", "IKZF4",
    "TNFRSF18", "TNFRSF4", "CCR8", "ENTPD1", "IL10", "TGFB1"
  ),
  "Activation checkpoint" = c(
    "ICOS", "PDCD1", "LAG3", "HAVCR2", "TOX", "BATF", "IRF1",
    "NR3C1", "CXCR3", "CXCR4"
  ),
  "Effector cytotoxic context" = c(
    "NKG7", "GNLY", "PRF1", "GZMA", "GZMB", "GZMH",
    "IFNG", "TNF", "CCL3", "CCL4", "FASLG"
  ),
  "Stress secretory fitness" = c(
    "XBP1", "CEBPB", "HIF1A", "SLC2A1", "MKI67", "TOP2A"
  )
)

# Command-line flags override these editable defaults.
pyscenic_defaults <- list(
  project_dir = infer_project_dir(),
  auc_loom = "pyscenic_10k/auc_mtx.loom",
  regulons_csv = "pyscenic_10k/regulons.csv",
  adj_tsv = "pyscenic_10k/adjacencies.tsv",
  seurat_rds = "rds/all_seurat_celltype.rds",
  assay = "RNA",
  expr_layer = "data",
  group_by = "cell_type",
  reduction = "umap.unintegrated",
  n_top_regulons = 30L,
  sox4_top_targets = 30L,
  figure_dir = file.path("figures", "13_pySCENIC_visualization"),
  table_dir = "table/pyscenic",
  result_rds = "rds/pyscenic_visualization_result.rds",
  overwrite = force_pyscenic_visualization,
  overwrite_plots = force_pyscenic_visualization_plot
)

# Workflow: helpers share the parameters and intermediate data in this step scope.
run_13_pySCENIC_visualization <- function() {
  # ---------------------------------------------------------------------------
  # Main workflow
  # ---------------------------------------------------------------------------

  # 1. Resolve paths, validate inputs, and create output directories.
  config <- parse_args(commandArgs(trailingOnly = TRUE))

  setwd(config$project_dir)

  figure_dir <- config$figure_dir

  check_file(config$auc_loom, "pySCENIC AUCell loom")

  check_file(config$seurat_rds, "annotated Seurat RDS")

  dir.create(config$figure_dir, recursive = TRUE, showWarnings = FALSE)

  dir.create(config$table_dir, recursive = TRUE, showWarnings = FALSE)

  dir.create(dirname(config$result_rds), recursive = TRUE, showWarnings = FALSE)

  # 2. Read AUCell activity and align it with Seurat metadata/UMAP cells.
  message("Reading regulon AUC matrix: ", config$auc_loom)

  auc_matrix <- read_regulon_auc(config$auc_loom)

  seurat_obj <- readRDS(config$seurat_rds)

  if ("group" %in% colnames(seurat_obj@meta.data)) {
    seurat_obj$group <- normalise_group_values(seurat_obj$group)
  }

  if ("sample_name" %in% colnames(seurat_obj@meta.data)) {
    seurat_obj$sample_name <- normalise_sample_name_values(seurat_obj$sample_name)
  }

  aligned <- align_auc_and_seurat(
    auc_matrix,
    seurat_obj,
    config$group_by,
    config$reduction
  )

  auc_matrix <- aligned$auc

  seurat_obj <- aligned$seurat

  groups <- aligned$groups

  group_palette <- get_group_palette(config$group_by, groups)

  message(
    "Aligned ", ncol(auc_matrix), " cells and ",
    nrow(auc_matrix), " regulons."
  )

  # 3. Rank regulons by between-group variation for grouped summaries.
  summary_result <- summarise_regulons(auc_matrix, groups)

  n_top <- min(config$n_top_regulons, nrow(auc_matrix))

  top_regulons <- summary_result$top_regulons[seq_len(n_top)]

  # 4. Write tidy summary statistics and the exact regulon order used in plots.
  write_csv(
    summary_result$stats %>% arrange(desc(specificity), regulon, group),
    file.path(config$table_dir, "pyscenic_regulon_activity_by_group.csv")
  )

  write_lines(
    top_regulons,
    file.path(config$table_dir, "pyscenic_selected_regulons.txt")
  )

  # 5. Heatmap: relative group activity. Each row is standardized independently,
  # so colors compare groups within a regulon, not absolute AUC across regulons.
  heatmap_matrix <- summary_result$zscore[top_regulons, , drop = FALSE]

  regulon_heatmap <- Heatmap(
    heatmap_matrix,
    name = "z-score",
    col = colorRamp2(c(-2, 0, 2), c("#2166AC", "#F7F7F7", "#B2182B")),
    cluster_rows = FALSE,
    cluster_columns = TRUE,
    show_row_names = TRUE,
    row_names_gp = gpar(fontsize = 12, fontfamily = publication_font_family()),
    column_names_gp = gpar(fontsize = 12, fontfamily = publication_font_family()),
    width = grid::unit(ncol(heatmap_matrix) * 6, "mm"),
    height = grid::unit(nrow(heatmap_matrix) * 6, "mm"),
    border = TRUE
  )

  save_heatmap(
    regulon_heatmap,
    paste0("pyscenic_regulon_activity_heatmap_by_", config$group_by),
    width = 8,
    height = max(6, nrow(heatmap_matrix) * 0.25),
    overwrite = config$overwrite_plots,
    orientation = "landscape",
    fit = FALSE
  )

  # 6. Dot plot: color shows absolute mean AUC; point size shows the percentage
  # of cells above the regulon's global median AUC.
  dotplot_data <- make_dotplot_data(auc_matrix, groups, top_regulons)

  dotplot_data$regulon <- factor(dotplot_data$regulon, levels = rev(top_regulons))

  dotplot_data$group <- factor(dotplot_data$group, levels = unique(groups))

  dotplot <- ggplot(dotplot_data, aes(group, regulon)) +
    geom_point(aes(size = percent_active, color = mean_auc)) +
    scale_color_viridis_c(option = "plasma") +
    scale_size(range = c(1, 7)) +
    theme_bw() +
    theme(
      axis.title = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid = element_line(linewidth = 0.2, color = "grey90")
    ) +
    labs(color = "Mean AUC", size = "% above median")

  save_plot(
    dotplot,
    paste0("pyscenic_regulon_activity_dotplot_by_", config$group_by),
    width = max(8, length(unique(groups)) * 0.8),
    height = max(7, length(top_regulons) * 0.25),
    overwrite = config$overwrite_plots,
    orientation = "landscape",
    fit = FALSE
  )

  # 7. Curated TF panel: preserve the supplied biological interpretation table,
  # match TF symbols to pySCENIC regulon names, and draw focused activity plots.
  curated_tf_table <- make_curated_tf_annotations() %>%
    match_curated_regulons(rownames(auc_matrix))

  write_csv(
    curated_tf_table,
    file.path(config$table_dir, "pyscenic_curated_tf_interpretation.csv")
  )

  detected_curated <- curated_tf_table %>% filter(detected)

  if (nrow(detected_curated) == 0L) {
    message("[SKIP] None of the curated TF regulons were detected in the AUCell loom.")
  } else {
    curated_regulons <- detected_curated$matched_regulon
    curated_tf_labels <- ifelse(
      is.na(detected_curated$regulon_sign),
      detected_curated$tf,
      paste0(detected_curated$tf, " (", detected_curated$regulon_sign, ")")
    )

    curated_heatmap_matrix <- summary_result$zscore[curated_regulons, , drop = FALSE]
    rownames(curated_heatmap_matrix) <- curated_tf_labels
    if (config$group_by == "cell_type" && exists("cell_type_levels", inherits = TRUE)) {
      ordered_cell_types <- get("cell_type_levels", inherits = TRUE)
      ordered_columns <- ordered_cell_types[ordered_cell_types %in% colnames(curated_heatmap_matrix)]
      ordered_columns <- c(ordered_columns, setdiff(colnames(curated_heatmap_matrix), ordered_columns))
      curated_heatmap_matrix <- curated_heatmap_matrix[, ordered_columns, drop = FALSE]
    }
    if (!requireNamespace("SeuratExtend", quietly = TRUE)) {
      stop("SeuratExtend is required for the curated TF heatmap.", call. = FALSE)
    }
    curated_heatmap <- SeuratExtend::Heatmap(
      curated_heatmap_matrix,
      lab_fill = "zscore"
    )
    save_complex_heatmap(
      curated_heatmap,
      file.path(config$figure_dir, "pyscenic_curated_tf_heatmap"),
      width = 9,
      height = max(5, nrow(detected_curated) * 0.34),
      overwrite = config$overwrite_plots
    )

  }

  curated_tf_expression_matrix <- get_expression_matrix(
    seurat_obj = seurat_obj,
    assay = config$assay,
    layer = config$expr_layer,
    features = curated_tf_table$tf,
    cells = colnames(auc_matrix)
  )

  curated_tf_expression_status <- curated_tf_table %>%
    transmute(
      tf,
      expression_detected = tf %in% rownames(curated_tf_expression_matrix)
    )

  write_csv(
    curated_tf_expression_status,
    file.path(config$table_dir, "pyscenic_curated_tf_feature_status.csv")
  )

  # 8. Focused Vd2 effector-state comparison. This reuses the all-cell
  # pySCENIC AUCell matrix already loaded above; it does not rerun pySCENIC on
  # the three cell types. The subset is only for visualization/statistics.
  vd2_effector_comparison <- make_vd2_effector_comparison(
    auc_matrix = auc_matrix,
    seurat_obj = seurat_obj,
    states = vd2_effector_compare_states,
    curated_tfs = vd2_effector_curated_tfs,
    top_n = config$n_top_regulons
  )

  if (is.null(vd2_effector_comparison)) {
    message("[SKIP] Vd2 effector pySCENIC comparison was not generated.")
  } else {
    write_csv(
      vd2_effector_comparison$delta_table,
      file.path(config$table_dir, "pyscenic_vd2_effector_regulon_delta.csv")
    )

    vd2_effector_dotplot <- plot_vd2_effector_dotplot(vd2_effector_comparison$dotplot_data)
    save_ggplot(
      vd2_effector_dotplot,
      file.path(config$figure_dir, "pyscenic_vd2_effector_regulon_dotplot"),
      width = 8,
      height = max(6, length(unique(vd2_effector_comparison$dotplot_data$tf)) * 0.28),
      overwrite = config$overwrite_plots
    )

  }

  # 9. ZOL FOXP3+ Vd2 focused function-gene view. This combines the all-cell
  # pySCENIC FOXP3 regulon AUC, if detected, with expression of regulatory,
  # checkpoint, effector-context, and stress/fitness genes across all Vd2
  # states. It is a visualization/statistics subset only.
  zol_foxp3_function_result <- make_zol_foxp3_function_gene_analysis(
    auc_matrix = auc_matrix,
    seurat_obj = seurat_obj,
    assay = config$assay,
    layer = config$expr_layer,
    states = zol_foxp3_vd2_states,
    gene_sets = zol_foxp3_function_gene_sets
  )

  if (is.null(zol_foxp3_function_result)) {
    message("[SKIP] ZOL FOXP3+ Vd2 function-gene analysis was not generated.")
  } else {
    if (nrow(zol_foxp3_function_result$expression_summary) > 0L) {
      write_csv(
        zol_foxp3_function_result$expression_summary,
        file.path(config$table_dir, "pyscenic_zol_foxp3_vd2_function_gene_summary.csv")
      )
    }
    if (nrow(zol_foxp3_function_result$delta_table) > 0L) {
      write_csv(
        zol_foxp3_function_result$delta_table,
        file.path(config$table_dir, "pyscenic_zol_foxp3_vd2_function_gene_delta.csv")
      )
    }
    if (is.null(zol_foxp3_function_result$heatmap)) {
      message("[SKIP] ZOL FOXP3+ function-gene heatmap has no expression data.")
    } else {
      save_heatmap(
        zol_foxp3_function_result$heatmap,
        "pyscenic_zol_foxp3_vd2_function_gene_heatmap",
        width = max(8, length(zol_foxp3_function_result$states) * 0.8),
        height = max(8, length(unique(zol_foxp3_function_result$expression_summary$gene)) * 0.25),
        overwrite = config$overwrite_plots,
        orientation = "landscape",
        fit = FALSE
      )
    }
    if (is.null(zol_foxp3_function_result$dotplot)) {
      message("[SKIP] ZOL FOXP3+ function-gene dotplot has no expression data.")
    } else {
      save_ggplot(
        zol_foxp3_function_result$dotplot,
        file.path(config$figure_dir, "pyscenic_zol_foxp3_vd2_function_gene_dotplot"),
        width = max(8, length(zol_foxp3_function_result$states) * 0.8),
        height = 8,
        overwrite = config$overwrite_plots
      )
    }
  }

  # 10. SOX4 target relationship panel. Direction is inferred from Spearman
  # correlation between SOX4 regulon AUC and target-gene expression within each
  # T-cell state: positive rho = promotion association, negative rho =
  # inhibition association. This is an association visualization, not proof of
  # direct activation/repression.
  sox4_result <- make_sox4_associations(
    auc_matrix = auc_matrix,
    seurat_obj = seurat_obj,
    groups = groups,
    regulons_csv = config$regulons_csv,
    adj_tsv = config$adj_tsv,
    assay = config$assay,
    layer = config$expr_layer,
    top_targets = config$sox4_top_targets
  )

  if (nrow(sox4_result$target_table) > 0L) {
    write_csv(
      sox4_result$target_table,
      file.path(config$table_dir, "pyscenic_sox4_target_associations.csv")
    )
  }

  if (!is.na(sox4_result$sox4_regulon) &&
    nrow(sox4_result$target_table) > 0L &&
    nrow(sox4_result$expression_matrix) > 0L) {
    sox4_heatmap <- make_sox4_heatmap(
      sox4_result$expression_matrix,
      groups,
      sox4_result$target_table
    )
    if (is.null(sox4_heatmap)) {
      message("[SKIP] SOX4 target expression heatmap has no available target genes.")
    } else {
      save_complex_heatmap(
        sox4_heatmap,
        file.path(config$figure_dir, "pyscenic_sox4_target_expression_heatmap"),
        width = 10,
        height = max(6, nrow(sox4_result$expression_matrix) * 0.24),
        overwrite = config$overwrite_plots
      )
    }

  }

  # 11. Save the aligned AUC matrix and derived summaries for custom follow-up
  # plots without reopening the loom. This object can be large because it
  # contains regulon activity for every aligned cell.
  # Dedicated TF activity, motif-pruned target enrichment and sample-level pathway links.
  tf_function_result <- NULL
  if (tf_function_enabled) tf_function_result <- run_tf_function_comparison(
    auc_matrix, seurat_obj, config, tfs = tf_function_tfs,
    gene_sets = tf_function_gene_sets, gmt_files = tf_function_gmt_files,
    min_cells = tf_function_min_cells, min_genes = tf_function_min_genes,
    min_samples = tf_function_min_samples, chunk_cells = tf_function_chunk_cells,
    auc_fraction = tf_function_auc_fraction, max_pathways = tf_function_max_pathways, seed = downstream_seed)

  result <- list(
    auc_matrix = auc_matrix,
    group_by = config$group_by,
    groups = groups,
    mean_auc_by_group = summary_result$mean,
    zscore_by_group = summary_result$zscore,
    specificity = summary_result$specificity,
    selected_regulons = top_regulons,
    curated_tf_table = curated_tf_table,
    detected_curated_regulons = detected_curated,
    curated_tf_expression_status = curated_tf_expression_status,
    vd2_effector_comparison = vd2_effector_comparison,
    zol_foxp3_function_result = zol_foxp3_function_result,
    tf_function_result = tf_function_result,
    sox4_result = sox4_result,
    aligned_cells = colnames(auc_matrix)
  )

  if (config$overwrite || !file.exists(config$result_rds)) {
    saveRDS(result, config$result_rds)
  } else {
    message("[SKIP] Existing result RDS: ", config$result_rds)
  }

  message("pySCENIC visualization complete.")
}

# Execute this step with the settings above.
set.seed(downstream_seed)
run_downstream_step("13_pySCENIC_visualization", envir = environment())
