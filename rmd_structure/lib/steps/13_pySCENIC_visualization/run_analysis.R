# Implementation settings are supplied by 13_pySCENIC_visualization.Rmd.
run_analysis <- function() {
  figure_dir <- config$figure_dir

  check_file(config$auc_loom, "pySCENIC AUCell loom")

  check_file(config$seurat_rds, "annotated Seurat RDS")

  dir.create(config$figure_dir, recursive = TRUE, showWarnings = FALSE)

  dir.create(config$table_dir, recursive = TRUE, showWarnings = FALSE)

  dir.create(dirname(config$result_rds), recursive = TRUE, showWarnings = FALSE)

  message("Reading regulon AUC matrix: ", config$auc_loom)

  auc_matrix <- read_regulon_auc(config$auc_loom)

  seurat_obj <- readRDS(config$seurat_rds)

  if ("group" %in% colnames(seurat_obj@meta.data)) {
      seurat_obj$group <- normalise_group_values(seurat_obj$group)
  }

  if ("sample_name" %in% colnames(seurat_obj@meta.data)) {
      seurat_obj$sample_name <- normalise_sample_name_values(seurat_obj$sample_name)
  }

  aligned <- align_auc_and_seurat(auc_matrix, seurat_obj, config$group_by, config$reduction)

  auc_matrix <- aligned$auc

  seurat_obj <- aligned$seurat

  groups <- aligned$groups

  group_palette <- get_group_palette(config$group_by, groups)

  message("Aligned ", ncol(auc_matrix), " cells and ", nrow(auc_matrix), " regulons.")

  summary_result <- summarise_regulons(auc_matrix, groups)

  n_top <- min(config$n_top_regulons, nrow(auc_matrix))

  top_regulons <- summary_result$top_regulons[seq_len(n_top)]

  write_csv(summary_result$stats %>% arrange(desc(specificity), regulon, group), file.path(config$table_dir,
      "pyscenic_regulon_activity_by_group.csv"))

  write_lines(top_regulons, file.path(config$table_dir, "pyscenic_selected_regulons.txt"))

  heatmap_matrix <- summary_result$zscore[top_regulons, , drop = FALSE]

  regulon_heatmap <- Heatmap(heatmap_matrix, name = "z-score", col = colorRamp2(c(-2, 0, 2), c("#2166AC",
      "#F7F7F7", "#B2182B")), cluster_rows = FALSE, cluster_columns = TRUE, show_row_names = TRUE, row_names_gp = gpar(fontsize = 12,
      fontfamily = publication_font_family()), column_names_gp = gpar(fontsize = 12, fontfamily = publication_font_family()),
      width = grid::unit(ncol(heatmap_matrix) * 6, "mm"), height = grid::unit(nrow(heatmap_matrix) * 6,
          "mm"), border = TRUE)

  save_heatmap(regulon_heatmap, paste0("pyscenic_regulon_activity_heatmap_by_", config$group_by), width = 8,
      height = max(6, nrow(heatmap_matrix) * 0.25), overwrite = config$overwrite_plots, orientation = "landscape",
      fit = FALSE)

  dotplot_data <- make_dotplot_data(auc_matrix, groups, top_regulons)

  dotplot_data$regulon <- factor(dotplot_data$regulon, levels = rev(top_regulons))

  dotplot_data$group <- factor(dotplot_data$group, levels = unique(groups))

  dotplot <- ggplot(dotplot_data, aes(group, regulon)) + geom_point(aes(size = percent_active, color = mean_auc)) +
      scale_color_viridis_c(option = "plasma") + scale_size(range = c(1, 7)) + theme_bw() + theme(axis.title = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_line(linewidth = 0.2, color = "grey90")) +
      labs(color = "Mean AUC", size = "% above median")

  save_plot(dotplot, paste0("pyscenic_regulon_activity_dotplot_by_", config$group_by), width = max(8, length(unique(groups)) *
      0.8), height = max(7, length(top_regulons) * 0.25), overwrite = config$overwrite_plots, orientation = "landscape",
      fit = FALSE)

  curated_tf_table <- make_curated_tf_annotations() %>% match_curated_regulons(rownames(auc_matrix))

  write_csv(curated_tf_table, file.path(config$table_dir, "pyscenic_curated_tf_interpretation.csv"))

  detected_curated <- curated_tf_table %>% filter(detected)

  if (nrow(detected_curated) == 0L) {
      message("[SKIP] None of the curated TF regulons were detected in the AUCell loom.")
  } else {
      curated_regulons <- detected_curated$matched_regulon
      curated_tf_labels <- ifelse(is.na(detected_curated$regulon_sign), detected_curated$tf, paste0(detected_curated$tf,
          " (", detected_curated$regulon_sign, ")"))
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
      curated_heatmap <- SeuratExtend::Heatmap(curated_heatmap_matrix, lab_fill = "zscore")
      save_complex_heatmap(curated_heatmap, file.path(config$figure_dir, "pyscenic_curated_tf_heatmap"),
          width = 9, height = max(5, nrow(detected_curated) * 0.34), overwrite = config$overwrite_plots)
  }

  curated_tf_expression_matrix <- get_expression_matrix(seurat_obj = seurat_obj, assay = config$assay,
      layer = config$expr_layer, features = curated_tf_table$tf, cells = colnames(auc_matrix))

  curated_tf_expression_status <- curated_tf_table %>% transmute(tf, expression_detected = tf %in% rownames(curated_tf_expression_matrix))

  write_csv(curated_tf_expression_status, file.path(config$table_dir, "pyscenic_curated_tf_feature_status.csv"))

  vd2_effector_comparison <- make_vd2_effector_comparison(auc_matrix = auc_matrix, seurat_obj = seurat_obj,
      states = vd2_effector_compare_states, curated_tfs = vd2_effector_curated_tfs, top_n = config$n_top_regulons)

  if (is.null(vd2_effector_comparison)) {
      message("[SKIP] Vd2 effector pySCENIC comparison was not generated.")
  } else {
      write_csv(vd2_effector_comparison$delta_table, file.path(config$table_dir, "pyscenic_vd2_effector_regulon_delta.csv"))
      vd2_effector_dotplot <- plot_vd2_effector_dotplot(vd2_effector_comparison$dotplot_data)
      save_ggplot(vd2_effector_dotplot, file.path(config$figure_dir, "pyscenic_vd2_effector_regulon_dotplot"),
          width = 8, height = max(6, length(unique(vd2_effector_comparison$dotplot_data$tf)) * 0.28), overwrite = config$overwrite_plots)
  }

  zol_foxp3_function_result <- make_zol_foxp3_function_gene_analysis(auc_matrix = auc_matrix, seurat_obj = seurat_obj,
      assay = config$assay, layer = config$expr_layer, states = zol_foxp3_vd2_states, gene_sets = zol_foxp3_function_gene_sets)

  if (is.null(zol_foxp3_function_result)) {
      message("[SKIP] ZOL FOXP3+ Vd2 function-gene analysis was not generated.")
  } else {
      if (nrow(zol_foxp3_function_result$expression_summary) > 0L) {
          write_csv(zol_foxp3_function_result$expression_summary, file.path(config$table_dir, "pyscenic_zol_foxp3_vd2_function_gene_summary.csv"))
      }
      if (nrow(zol_foxp3_function_result$delta_table) > 0L) {
          write_csv(zol_foxp3_function_result$delta_table, file.path(config$table_dir, "pyscenic_zol_foxp3_vd2_function_gene_delta.csv"))
      }
      if (is.null(zol_foxp3_function_result$heatmap)) {
          message("[SKIP] ZOL FOXP3+ function-gene heatmap has no expression data.")
      }
      else {
          save_heatmap(zol_foxp3_function_result$heatmap, "pyscenic_zol_foxp3_vd2_function_gene_heatmap",
              width = max(8, length(zol_foxp3_function_result$states) * 0.8), height = max(8, length(unique(zol_foxp3_function_result$expression_summary$gene)) *
                  0.25), overwrite = config$overwrite_plots, orientation = "landscape", fit = FALSE)
      }
      if (is.null(zol_foxp3_function_result$dotplot)) {
          message("[SKIP] ZOL FOXP3+ function-gene dotplot has no expression data.")
      }
      else {
          save_ggplot(zol_foxp3_function_result$dotplot, file.path(config$figure_dir, "pyscenic_zol_foxp3_vd2_function_gene_dotplot"),
              width = max(8, length(zol_foxp3_function_result$states) * 0.8), height = 8, overwrite = config$overwrite_plots)
      }
  }

  sox4_result <- make_sox4_associations(auc_matrix = auc_matrix, seurat_obj = seurat_obj, groups = groups,
      regulons_csv = config$regulons_csv, adj_tsv = config$adj_tsv, assay = config$assay, layer = config$expr_layer,
      top_targets = config$sox4_top_targets)

  if (nrow(sox4_result$target_table) > 0L) {
      write_csv(sox4_result$target_table, file.path(config$table_dir, "pyscenic_sox4_target_associations.csv"))
  }

  if (!is.na(sox4_result$sox4_regulon) && nrow(sox4_result$target_table) > 0L && nrow(sox4_result$expression_matrix) >
      0L) {
      sox4_heatmap <- make_sox4_heatmap(sox4_result$expression_matrix, groups, sox4_result$target_table)
      if (is.null(sox4_heatmap)) {
          message("[SKIP] SOX4 target expression heatmap has no available target genes.")
      }
      else {
          save_complex_heatmap(sox4_heatmap, file.path(config$figure_dir, "pyscenic_sox4_target_expression_heatmap"),
              width = 10, height = max(6, nrow(sox4_result$expression_matrix) * 0.24), overwrite = config$overwrite_plots)
      }
  }

  # Dedicated TF activity, motif-pruned target enrichment and sample-level pathway links.
  tf_function_result <- NULL
  if (tf_function_enabled) tf_function_result <- run_tf_function_comparison(
    auc_matrix, seurat_obj, config, tfs = tf_function_tfs,
    gene_sets = tf_function_gene_sets, gmt_files = tf_function_gmt_files,
    min_cells = tf_function_min_cells, min_genes = tf_function_min_genes,
    min_samples = tf_function_min_samples, chunk_cells = tf_function_chunk_cells,
    auc_fraction = tf_function_auc_fraction, max_pathways = tf_function_max_pathways, seed = downstream_seed)

  result <- list(auc_matrix = auc_matrix, group_by = config$group_by, groups = groups, mean_auc_by_group = summary_result$mean,
      zscore_by_group = summary_result$zscore, specificity = summary_result$specificity, selected_regulons = top_regulons,
      curated_tf_table = curated_tf_table, detected_curated_regulons = detected_curated, curated_tf_expression_status = curated_tf_expression_status,
      vd2_effector_comparison = vd2_effector_comparison, zol_foxp3_function_result = zol_foxp3_function_result,
      tf_function_result = tf_function_result, sox4_result = sox4_result, aligned_cells = colnames(auc_matrix))

  if (config$overwrite || !file.exists(config$result_rds)) {
      saveRDS(result, config$result_rds)
  } else {
      message("[SKIP] Existing result RDS: ", config$result_rds)
  }

  message("pySCENIC visualization complete.")
}
