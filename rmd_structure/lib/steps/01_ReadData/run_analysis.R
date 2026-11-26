# Implementation settings are supplied by 01_ReadData.Rmd.
run_analysis <- function() {
  # 1. Resolve Cell Ranger multi paths and sample_id/group/timepoint metadata.
  # Input directories retain raw IDs; labels normalize Naive to Unexpanded.
  dir.create(rds_dir, showWarnings = FALSE)

  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  dir.create(soupx_dir, showWarnings = FALSE)

  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

  sample_list <- dir(cellranger_dir)

  raw_matrix_filepath <- paste0(cellranger_dir, "/", sample_list, "/outs/multi/count/raw_feature_bc_matrix/")

  filtered_matrix_filepath <- paste0(cellranger_dir, "/", sample_list, "/outs/per_sample_outs/", sample_list,
      "/count/sample_filtered_feature_bc_matrix/")

  data_annotation_filepath <- paste0(cellranger_dir, "/", sample_list, "/outs/multi/vdj_t_gd/all_contig_annotations.csv")

  meta <- read.csv(metadata_file)

  meta$group <- factor(normalise_group_values(meta$group), levels = group_levels)

  meta$sample_name <- paste0(meta$group, "_", meta$timepoint)

  validate_join_key(meta, "sample_id", "Sample metadata", require_unique = TRUE)

  # 2. Summarize every sample, including Blank-2, before exclusions. Original
  # filtered-GEX counts become the baseline for cumulative filtering retention.
  pre_exclusion_summaries <- vector("list", nrow(meta))

  included_annotations <- list()

  for (i in seq_len(nrow(meta))) {
      sample_id <- meta$sample_id[i]
      sample_index <- match(sample_id, sample_list)
      if (is.na(sample_index))
          stop("Missing Cell Ranger output for configured sample: ", sample_id)
      gex_barcodes <- read_filtered_gex_barcodes(filtered_matrix_filepath[sample_index])
      annotation <- read_vdj_annotation(data_annotation_filepath[sample_index], sample_id)
      excluded <- sample_id %in% excluded_sample_id
      reason <- if (!excluded)
          ""
      else if (sample_id == "Blank-2") {
          "Configured exclusion: Blank-2 (historically reported fewer than 1000 cells)"
      }
      else "Explicitly listed in excluded_sample_id"
      pre_exclusion_summaries[[i]] <- summarise_pre_exclusion_sample(annotation, gex_barcodes, sample_id,
          meta$sample_name[i], as.character(meta$group[i]), excluded, reason)
      if (!excluded)
          included_annotations[[sample_id]] <- annotation
  }

  pre_exclusion_samples <- bind_rows(lapply(pre_exclusion_summaries, `[[`, "samples"))

  pre_exclusion_contigs <- bind_rows(lapply(pre_exclusion_summaries, `[[`, "contigs"))

  # Reject changed baseline counts/exclusions if older RDS files will remain.
  # Set rebuild_data=TRUE in the Rmd when those checkpoints must be replaced.
  check_step1_baseline_replacement(pre_exclusion_samples, pre_exclusion_sample_csv,
    c(vdj_annotation_filtered_rds, vdj_annotation_stat_rds, seurat_before_filtering_rds), rebuild_data)

  write.csv(pre_exclusion_samples, pre_exclusion_sample_csv, row.names = FALSE)

  write.csv(pre_exclusion_contigs, pre_exclusion_contig_csv, row.names = FALSE)

  write.csv(pre_exclusion_samples %>% filter(excluded), sample_exclusions_csv, row.names = FALSE)

  original_sample_counts <- pre_exclusion_samples %>% transmute(sample_id, sample_name, original_cells = pre_exclusion_gex_cells)

  sample_filter_stats <- pre_exclusion_samples %>% transmute(filter_name = "initial_sample_exclusion",
      sample_id, sample_name, threshold = paste0("sample_id not in {", paste(excluded_sample_id, collapse = ","),
          "}"), before_cells = pre_exclusion_gex_cells, filtered_cells = cells_removed_by_sample_exclusion,
      after_cells = post_sample_exclusion_gex_cells, percent_filtered = percent_removed_by_sample_exclusion,
      exclusion_reason)

  write_filter_stats(annotate_filter_stats(sample_filter_stats, original_sample_counts, stage_order = 1L),
      filter_stats_file, save_plot = save_plot)

  rm(pre_exclusion_summaries, annotation, gex_barcodes)

  meta <- meta %>% filter(!sample_id %in% excluded_sample_id)

  meta$sample_name <- factor(meta$sample_name, levels = sample_name_levels)

  keep_samples <- sample_list %in% meta$sample_id

  sample_list <- sample_list[keep_samples]

  raw_matrix_filepath <- raw_matrix_filepath[keep_samples]

  filtered_matrix_filepath <- filtered_matrix_filepath[keep_samples]

  data_annotation_filepath <- data_annotation_filepath[keep_samples]

  # 3. Join included samples to metadata and prepare productive VDJ records.
  # Exclusion is configured by ID, not an automatic <1000-cell threshold.
  all_annotation <- bind_rows(included_annotations[sample_list])

  rm(included_annotations)

  validate_join_key(all_annotation, "sample", "VDJ annotations")

  validate_join_key(meta, "sample_id", "Sample metadata", require_unique = TRUE)

  all_annotation <- all_annotation %>% inner_join(meta, by = c(sample = "sample_id"))

  if (nrow(all_annotation) == 0) {
      stop("No VDJ annotation samples matched `sample_id` in metadata. Check Cell Ranger sample names and config/samples.csv.",
          call. = FALSE)
  }

  all_annotation <- add_v_gene_flags(all_annotation)

  save_rds_if_missing(all_annotation, preproductive_annotation_rds,
    "pre-productivity-filter VDJ annotations", overwrite = rebuild_data)

  # Productive selection filters contig rows, not the expression cell set.
  # trd/trg count productive contig rows per barcode, not unique clonotypes.
  all_annotation_filter <- all_annotation %>% filter(productive == "true")

  annotation_stat <- all_annotation_filter %>% group_by(barcode) %>% summarise(trd = sum(chain == "TRD"),
      trg = sum(chain == "TRG"))

  annotation_gene_flags <- all_annotation_filter[, c("barcode", "Vd1", "Vd2", "Vd3", "Vg2", "Vg3", "Vg4",
      "Vg5", "Vg8", "Vg9")] %>% distinct()

  validate_join_key(annotation_stat, "barcode", "VDJ chain-count summary", require_unique = TRUE)

  validate_join_key(annotation_gene_flags, "barcode", "VDJ gene flags", require_unique = TRUE)

  annotation_stat <- annotation_stat %>% inner_join(annotation_gene_flags, by = "barcode")

  save_rds_if_missing(all_annotation_filter, vdj_annotation_filtered_rds, "filtered VDJ annotation RDS",
      overwrite = force_read_data)

  save_rds_if_missing(annotation_stat, vdj_annotation_stat_rds, "VDJ annotation stat RDS", overwrite = force_read_data)

  # 4. Correct each sample (or reuse SoupX), then merge once with ID prefixes.
  all_seurat_list <- lapply(seq_along(sample_list), function(i) {
      message("Running SoupX and reading 10x data for sample: ", sample_list[i])
      soupx_result <- run_soupx(sample_id = sample_list[i], raw_dir = raw_matrix_filepath[i], filtered_dir = filtered_matrix_filepath[i],
          out_dir = soupx_dir)
      tmp_count <- soupx_result$adjusted_counts
      tmp_se <- CreateSeuratObject(tmp_count, assay = "RNA", names.field = 1, names.delim = "_", meta.data = NULL,
          project = sample_list[i])
      tmp_se$soupx_contamination <- soupx_result$contamination_metadata[colnames(tmp_se), "rho"]
      tmp_se$soupx_umis <- soupx_result$contamination_metadata[colnames(tmp_se), "nUMIs"]
      tmp_se
  })

  all_seurat <- merge_seurat_samples(all_seurat_list, sample_list)

  rm(all_seurat_list)

  gc()

  sample_meta <- meta[match(all_seurat$orig.ident, meta$sample_id), ]

  if (any(is.na(sample_meta$sample_id))) {
      missing_samples <- unique(all_seurat$orig.ident[is.na(sample_meta$sample_id)])
      stop("Missing sample metadata for: ", paste(missing_samples, collapse = ", "))
  }

  all_seurat$sample_name <- sample_meta$sample_name

  all_seurat$group <- sample_meta$group

  all_seurat$group <- factor(all_seurat$group, levels = group_levels)

  all_seurat$sample_name <- factor(all_seurat$sample_name, levels = sample_name_levels)

  all_seurat$barcode <- colnames(all_seurat)

  # 5. Map productive chain counts to GEX cells. Unmatched cells receive zero
  # and remain in this checkpoint for step-2 doublet scoring and receptor QC.
  vdj_match <- match(all_seurat$barcode, annotation_stat$barcode)

  all_seurat$trd <- annotation_stat$trd[vdj_match]

  all_seurat$trg <- annotation_stat$trg[vdj_match]

  all_seurat$trd[is.na(all_seurat$trd)] <- 0

  all_seurat$trg[is.na(all_seurat$trg)] <- 0

  # Cell productivity uses all GEX cells; contig productivity uses all contigs
  # from included samples. TRD/TRG/either/both recovery uses all included GEX cells before
  # receptor filtering, including cells without productive contigs or VDJ calls.
  # The helper exports exact counts and denominators.
  annotation_summary <- save_productive_recovery_figures(
    all_annotation, all_seurat@meta.data, table_dir, overwrite = force_read_data_plot,
    group_colors = color_group, recovery_colors = color_palette_contig)

  # 6. Calculate RNA QC percentages without applying cell-level cutoffs.
  # Save the pre-filter object; step 2 performs both TRD/TRG receptor filters.
  all_seurat[["percent.mt"]] <- PercentageFeatureSet(all_seurat, pattern = "^MT-")

  all_seurat[["percent.ribo"]] <- PercentageFeatureSet(all_seurat, pattern = "^RP[LS]")

  save_rds_if_missing(all_seurat, seurat_before_filtering_rds, "pre-filter Seurat RDS", overwrite = force_read_data)

}
