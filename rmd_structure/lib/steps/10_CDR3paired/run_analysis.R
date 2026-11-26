# Implementation settings are supplied by 10_CDR3paired.Rmd.
run_analysis <- function() {
  dir.create(rds_dir, showWarnings = FALSE)

  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  dir.create(table_dir, showWarnings = FALSE)

  all_seurat_celltype <- read_rds_checked(seurat_celltype_rds, "annotated Seurat RDS")

  all_seurat_celltype <- normalise_metadata_levels(all_seurat_celltype)

  barcode_trgd_paired <- read_rds_checked(paired_cdr3_rds, "paired TRD/TRG CDR3 RDS") %>% mutate(group = factor(normalise_group_values(group),
      levels = group_levels), sample_name = factor(normalise_sample_name_values(sample_name), levels = sample_name_levels),
      cell_type = factor(cell_type, levels = cell_type_levels))

  barcode_paired_single_all <- get_single_pair_records(barcode_trgd_paired)

  barcode_paired_ranked <- rank_paired_clones(barcode_paired_single_all)

  pair_rank_metadata <- read_or_make_pair_rank_metadata(barcode_paired_ranked)

  all_seurat_celltype <- add_pair_rank_metadata(all_seurat_celltype, pair_rank_metadata)

  trdg_clone_dispersion <- calculate_trdg_clone_dispersion(all_seurat_celltype)

  write_csv_if_missing(trdg_clone_dispersion, trdg_clone_dispersion_csv, "TRD+TRG clone dispersion dictionary",
      overwrite = force_ranked_rds)

  plot_trdg_clone_dispersion_score <- plot_clone_dispersion_score(trdg_clone_dispersion)

  save_plot(plot_trdg_clone_dispersion_score, "trdg_clone_dispersion_score", 8, 5, overwrite = force_ranked_plot)

  plot_trdg_clone_dispersion_components <- plot_clone_dispersion_components(trdg_clone_dispersion)

  save_plot(plot_trdg_clone_dispersion_components, "trdg_clone_dispersion_components", 8, 4, overwrite = force_ranked_plot)

  plot_rank_top10_proportion <- plot_top10_pair_proportion(all_seurat_celltype)

  save_plot(plot_rank_top10_proportion, "plot_rank_top10_proportion", 10, 2, overwrite = force_ranked_plot)

  plot_rank_top10_celltype_proportion <- plot_top10_pair_celltype_proportion(all_seurat_celltype)

  save_plot(plot_rank_top10_celltype_proportion, "plot_rank_top10_celltype_proportion", 10, 5, overwrite = force_ranked_plot)

  plot_toprank_pair_clone_umap <- plot_top_pair_clone_umap(all_seurat_celltype)

  save_plot(plot_toprank_pair_clone_umap, "toprank_umap_TRDG_pair_clone", 8, 6, overwrite = force_ranked_plot)

  if (output_files_exist(toprank_cells_rds) && !force_ranked_rds) {
      message("[SKIP] Existing top-pair Vd2 cell metadata RDS: ", toprank_cells_rds)
      toprank_cell_metadata <- read_rds_checked(toprank_cells_rds, "top-pair Vd2 cell metadata RDS")
  } else {
      if (output_files_exist(toprank_cells_rds) && force_ranked_rds) {
          message("[FORCE] Rebuilding top-pair Vd2 cell metadata from current paired clone ranks: ", toprank_cells_rds)
      }
      else {
          message("[RUN] Building top-pair Vd2 cell metadata: ", toprank_cells_rds)
      }
      toprank_vd2_pairs <- choose_top_vd2_pairs(barcode_paired_ranked, target_cells = toprank_target_cells)
      write_csv_if_missing(toprank_vd2_pairs, toprank_vd2_pairs_csv, "top-pair Vd2 TRD/TRG table", overwrite = force_ranked_rds)
      message("Selected ", nrow(toprank_vd2_pairs), " Vd2 TRD/TRG pairs covering ", max(toprank_vd2_pairs$cumulative_cells),
          " single-pair cells for Monocle3.")
      toprank_cell_metadata <- make_toprank_cell_metadata(all_seurat_celltype, toprank_vd2_pairs)
      save_rds_if_missing(toprank_cell_metadata, toprank_cells_rds, "top-pair Vd2 cell metadata RDS", overwrite = force_ranked_rds)
  }

  all_seurat_celltype_toprank <- subset_from_cell_metadata(all_seurat_celltype, toprank_cell_metadata)

  message("Monocle3 Vd2 top-pair Seurat subset cells: ", ncol(all_seurat_celltype_toprank))

  all_seurat_celltype_toprank <- add_pair_rank_metadata(all_seurat_celltype_toprank, pair_rank_metadata)

  all_seurat_celltype_toprank <- CellCycleScoring(all_seurat_celltype_toprank, s.features = cc.genes$s.genes,
      g2m.features = cc.genes$g2m.genes, set.ident = TRUE)

  plot_toprank_celltype <- plot_umap_cell_type(all_seurat_celltype_toprank)

  save_plot(plot_toprank_celltype, "toprank_umap_celltype", 8, 6, overwrite = force_ranked_plot)

  plot_toprank_subset_pair_clone_umap <- plot_top_pair_clone_umap(all_seurat_celltype_toprank)

  save_plot(plot_toprank_subset_pair_clone_umap, "toprank_subset_umap_TRDG_pair_clone", 8, 6, overwrite = force_ranked_plot)

  hallmark_heatmap_top_vd2_pairs <- make_hallmark_heatmap(all_seurat_celltype_toprank, vd2_hallmark_pathways, companion_name = "hallmark_heatmap_top_vd2_pairs")

  save_heatmap(hallmark_heatmap_top_vd2_pairs, "hallmark_heatmap_top_vd2_pairs", 16, 10, overwrite = force_ranked_plot)

  hallmark_heatmap_toprank_pair_clones <- make_top_pair_hallmark_heatmap(all_seurat_celltype_toprank, vd2_hallmark_pathways, companion_name = "hallmark_heatmap_toprank_TRDG_pair_clones")

  save_heatmap(hallmark_heatmap_toprank_pair_clones, "hallmark_heatmap_toprank_TRDG_pair_clones", 20, 14,
      overwrite = force_ranked_plot)

  all_seurat_celltype_vd2 <- subset(all_seurat_celltype, str_detect(cell_type, "Vd2"))

  hallmark_heatmap_all_vd2 <- make_hallmark_heatmap(all_seurat_celltype_vd2, vd2_hallmark_pathways, companion_name = "hallmark_heatmap_all_vd2")

  save_heatmap(hallmark_heatmap_all_vd2, "hallmark_heatmap_all_vd2", 16, 10, overwrite = force_ranked_plot)

  all_seurat_celltype_vd1 <- subset(all_seurat_celltype, str_detect(cell_type, "Vd1"))

  hallmark_heatmap_all_vd1 <- make_hallmark_heatmap(all_seurat_celltype_vd1, vd1_hallmark_pathways, companion_name = "hallmark_heatmap_all_vd1")

  save_heatmap(hallmark_heatmap_all_vd1, "hallmark_heatmap_all_vd1", 16, 10, overwrite = force_ranked_plot)

  cds_toprank <- run_pseudotime(all_seurat_celltype_toprank)

  plot_umap_pseudotime <- plot_pseudotime_umap(cds_toprank)

  save_plot(plot_umap_pseudotime, "plot_umap_pseudotime", 7, 5, overwrite = force_ranked_plot)

  plot_umap_cellcycle <- plot_cell_cycle_umap(cds_toprank)

  save_plot(plot_umap_cellcycle, "plot_umap_cellcycle", 10, 8, overwrite = force_ranked_plot)

  if (output_files_exist(graph_test_rds) && !force_ranked_rds) {
      message("[SKIP] Existing Monocle3 graph test RDS: ", graph_test_rds)
      pr_graph_test_res_toprank <- read_rds_checked(graph_test_rds, "Monocle3 graph test RDS")
  } else {
      if (output_files_exist(graph_test_rds) && force_ranked_rds) {
          message("[FORCE] Rebuilding Monocle3 graph test RDS: ", graph_test_rds)
      }
      pr_graph_test_res_toprank <- run_graph_test(cds_toprank)
      if (!is.null(pr_graph_test_res_toprank)) {
          save_rds_if_missing(pr_graph_test_res_toprank, graph_test_rds, "Monocle3 graph test RDS", overwrite = force_ranked_rds)
      }
  }

  pt_matrix <- make_pseudotime_heatmap_matrix(cds_toprank, pr_graph_test_res_toprank)

  if (is.null(pt_matrix)) {
      message("[SKIP] Pseudotime heatmap and Hallmark enrichment because graph_test output is unavailable.")
  } else {
      pseudotime_heatmap <- make_pseudotime_heatmap(pt_matrix)
      save_heatmap(pseudotime_heatmap, "pseudotime_heatmap", 10, 8, overwrite = force_ranked_plot)
      drawn_pseudotime_heatmap <- draw(pseudotime_heatmap)
      row_dendrogram <- row_dend(drawn_pseudotime_heatmap)
      hallmark_term2gene <- make_hallmark_term2gene()
      hallmark_enrichment_list <- lapply(row_dendrogram, function(dendrogram) {
          dendrogram %>% as.hclust() %>% cutree(h = 1) %>% names() %>% run_hallmark_enrich(hallmark_term2gene)
      })
      plot_hallmark_module_3 <- plot_hallmark_enrichment(hallmark_enrichment_list[[3]])
      if (is.null(plot_hallmark_module_3)) {
          message("[SKIP] Hallmark enrichment plot for cluster 3 has no enriched terms.")
      }
      else {
          plot_hallmark_module_3 <- plot_hallmark_module_3 + ggtitle("Hallmark Enrichment for Cluster 3")
          save_plot(plot_hallmark_module_3, "hallmark_enrichment_cluster_3", 8, 5, overwrite = force_ranked_plot)
      }
  }

  all_seurat_celltype_toprank <- GeneSetAnalysis(all_seurat_celltype_toprank, genesets = hall50$human)

  save_hallmark_pseudobulk(all_seurat_celltype_toprank@misc$AUCell$genesets,
    all_seurat_celltype_toprank, "all_seurat_celltype_toprank_heatmap_hallmark",
    pathways = vd2_hallmark_pathways, min_cells = hallmark_pseudobulk_min_cells,
    overwrite = force_ranked_plot)

  toprank_stats <- CalcStats(all_seurat_celltype_toprank@misc$AUCell$genesets, f = all_seurat_celltype_toprank$cell_type)

  toprank_display_stats <- toprank_stats[vd2_hallmark_pathways, , drop = FALSE]
  rownames(toprank_display_stats) <- format_hallmark_pathway_labels(rownames(toprank_display_stats))
  all_seurat_celltype_toprank_heatmap_hallmark <- SeuratExtend::Heatmap(
    toprank_display_stats, lab_fill = "zscore") + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), axis.text.x.bottom = element_text(angle = 90,
      hjust = 1, vjust = 0.5))

  save_heatmap(all_seurat_celltype_toprank_heatmap_hallmark, "all_seurat_celltype_toprank_heatmap_hallmark",
      16, 10, overwrite = force_ranked_plot)
}
