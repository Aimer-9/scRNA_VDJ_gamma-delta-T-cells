testthat::test_that("Rmd parameters reach receptor-filter helpers", {
  suppressPackageStartupMessages(library(dplyr))
  parameters <- test_parameters(2)
  parameters$max_trd_chains <- 1
  scope <- test_step_helpers(2, parameters)
  counts <- data.frame(barcode = c("A", "B"), trd = c(1, 2), trg = c(1, 1))
  testthat::expect_equal(scope$get_noise_barcodes(counts)$trd, "B")
  testthat::expect_equal(scope$max_trd_chains, 1)
})

testthat::test_that("marker CDR3 stays in the migrated repertoire calculations", {
  suppressPackageStartupMessages(library(dplyr))
  parameters <- test_parameters(6)
  scope <- test_step_helpers(6, parameters)
  annotation <- data.frame(barcode = paste0("cell", seq_len(6)),
    group = "MSH2", sample_name = "MSH2_3", cell_type = "Effector Vd1", chain = "TRD",
    cdr3 = c(rep(parameters$expanded_cdr3_label, 4), "OTHER_A", "OTHER_B"), umis = 1:6)
  frequencies <- scope$summarise_cdr3_frequency(annotation, c("sample_name", "group"))
  testthat::expect_true(parameters$expanded_cdr3_label %in% frequencies$cdr3)
  testthat::expect_equal(frequencies$n[frequencies$cdr3 == parameters$expanded_cdr3_label], 4)
  metrics <- scope$calculate_tcr_diversity_metrics(annotation)
  testthat::expect_equal(metrics$total_cells, 6)
  testthat::expect_equal(metrics$richness, 3L)
})

testthat::test_that("TCR feature exclusion preserves counts and configurable annotation works", {
  testthat::skip_if_not_installed("Seurat")
  suppressPackageStartupMessages(library(Seurat))
  parameters <- test_parameters(4)
  parameters$annotation_cluster_map["0"] <- "Effector Vd1"
  scope <- test_step_helpers(4, parameters)
  set.seed(parameters$seed)
  genes <- c("TRDV1", "TRGC1", paste0("GENE", 1:48))
  counts <- matrix(rpois(50 * 12, 3), nrow = 50, dimnames = list(genes, paste0("cell", 1:12)))
  object <- CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE))
  VariableFeatures(object) <- genes[1:8]
  result <- scope$exclude_tcr_variable_features(object, stage = "fixture", audit_dir = parameters$table_dir)
  testthat::expect_false(any(c("TRDV1", "TRGC1") %in% VariableFeatures(result)))
  testthat::expect_equal(SeuratObject::LayerData(result, layer = "counts"), SeuratObject::LayerData(object, layer = "counts"))
  result[[parameters$annotation_resolution]] <- "0"
  result <- scope$annotate_cell_types(result)
  testthat::expect_true(all(as.character(result$cell_type) == "Effector Vd1"))
})

testthat::test_that("additional cell rarefaction preserves legacy diversity definitions and marker sequences", {
  parameters <- test_parameters(6)
  parameters$rarefaction_min_cells <- 1L
  parameters$rarefaction_repeats <- 3L
  scope <- test_step_helpers(6, parameters)
  annotation <- data.frame(barcode = c("a", "a", "b"), group = "MSH2", sample_name = "MSH2_3",
    chain = "TRD", cdr3 = c(parameters$expanded_cdr3_label, "OTHER", parameters$expanded_cdr3_label))
  original <- scope$calculate_tcr_diversity_metrics(annotation)
  prepared <- scope$prepare_tcr_rarefaction(annotation)
  result <- scope$run_tcr_rarefaction(prepared, seed = parameters$seed,
    repeats = parameters$rarefaction_repeats, min_cells = parameters$rarefaction_min_cells, curve_points = 2L)
  full <- subset(result$full, chain == "TRD")
  testthat::expect_equal(original$total_cells, 3)
  testthat::expect_equal(full$unique_cells, 2)
  testthat::expect_equal(full$cell_cdr3_memberships, original$total_cells)
  testthat::expect_equal(full$shannon, original$shannon)
  testthat::expect_equal(full$gini, original$gini)
  testthat::expect_true(parameters$expanded_cdr3_label %in% prepared$pools[["MSH2_3::TRD"]]$clone_names)
})

testthat::test_that('default annotation uses the requested resolution-0.4 map', {
  parameters <- test_parameters(4)
  expected <- c('Memory Vd2','ZOL Effector Vd2','PAN Effector Vd2','Effector Vd1',
    'PAN Effector Vd2','Pre-activated Vd1','Effector Vd1','Effector Vd1','Naive Vd1',
    'PAN Effector Vd2','Pre-activated Vd2','PAN Effector Vd2','Pre-activated Vd1','ZOL FOXP3+ Vd2')
  testthat::expect_identical(parameters$annotation_resolution,'RNA_snn_res.0.4')
  testthat::expect_identical(unname(parameters$annotation_cluster_map[as.character(0:13)]),expected)
  testthat::expect_true(all(expected %in% parameters$cell_type_levels))
  testthat::expect_match(parameters$seurat_4_marker_file,'res_0_4.csv',fixed=TRUE)
})

testthat::test_that('VDJ gene-distribution size and spacing are editable', {
  parameters <- test_parameters(5)
  testthat::expect_equal(parameters$vdj_gene_point_size_range,c(2,20))
  testthat::expect_equal(parameters$vdj_gene_dodge_width,.5)
  testthat::expect_equal(parameters$vdj_vj_plot_height,5)
  testthat::expect_equal(parameters$vdj_jc_plot_height,4.5)
  scope <- new_step_scope(make_context(architecture_root,5,parameters),parameters)
  testthat::expect_identical(scope$format_vdj_segment_labels(c('TRDV1','TRGJ1','TRGC1')),
    c('Vδ1','Jγ1','Cγ1'))
})

testthat::test_that('rarefaction comparison typography and facet spacing are editable', {
  parameters <- test_parameters(6)
  testthat::expect_equal(parameters$rarefaction_comparison_font_size,14)
  testthat::expect_equal(parameters$rarefaction_facet_spacing_mm,1.5)
  scope <- new_step_scope(make_context(architecture_root,6,parameters),parameters)
  result <- list(standardized=data.frame())
  plot <- scope$plot_full_vs_rarefied(result)
  testthat::expect_equal(plot$theme$plot.title$size,16)
  testthat::expect_equal(attr(plot,'publication_theme_override')$legend.text$size,14)
})
