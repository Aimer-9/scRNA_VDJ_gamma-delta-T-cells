library(targets)

source("code/pipeline/R/config.R")
source("code/pipeline/R/legacy.R")

tar_option_set(packages = c("yaml"), format = "rds", seed = 1234)

list(
  tar_target(config_files, c("code/config/analysis.yaml", "code/config/params.yaml", "code/config/samples.csv"), format = "file"),
  tar_target(legacy_sources, file.path("code", "downstream", legacy_steps), format = "file"),
  tar_target(config, { config_files; read_pipeline_config() }),
  tar_target(samples, read_and_validate_samples(config)),
  tar_target(step_01_read_data, { legacy_sources; samples; run_legacy_step(config, "1_ReadData.R") }, format = "file"),
  tar_target(step_02_data_clean, { legacy_sources; run_legacy_step(config, "2_DataClean.R", step_01_read_data) }, format = "file"),
  tar_target(step_03_cluster_filtering, { legacy_sources; run_legacy_step(config, "3_ClusterFiltering.R", step_02_data_clean) }, format = "file"),
  tar_target(step_04_cell_annotation, { legacy_sources; run_legacy_step(config, "4_cellAnnotation.R", step_03_cluster_filtering) }, format = "file"),
  tar_target(step_05_vdj_gene, { legacy_sources; run_legacy_step(config, "5_VDJgene.R", step_04_cell_annotation) }, format = "file"),
  tar_target(step_06_cdr3_stat, { legacy_sources; run_legacy_step(config, "6_CDR3stat.R", step_05_vdj_gene) }, format = "file"),
  tar_target(step_07_cdr3_between_samples, { legacy_sources; run_legacy_step(config, "7_CDR3betweenSamples.R", step_05_vdj_gene) }, format = "file"),
  tar_target(step_08_cdr3_paired_sankey, { legacy_sources; run_legacy_step(config, "8_CDR3pairedSankey.R", step_05_vdj_gene) }, format = "file"),
  tar_target(step_09_vd1_vs_vd2, { legacy_sources; run_legacy_step(config, "9_Vd1vs2.R", step_04_cell_annotation) }, format = "file"),
  tar_target(step_10_cdr3_paired, { legacy_sources; run_legacy_step(config, "10_CDR3paired.R", step_08_cdr3_paired_sankey) }, format = "file"),
  tar_target(step_11_msh2, { legacy_sources; run_legacy_step(config, "11_MSH2.R", step_10_cdr3_paired) }, format = "file"),
)
