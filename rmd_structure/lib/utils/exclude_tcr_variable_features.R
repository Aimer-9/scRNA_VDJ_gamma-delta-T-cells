exclude_tcr_variable_features <- function(seurat_obj, stage, assay = "RNA", audit_dir = "table") {
  before <- SeuratObject::VariableFeatures(seurat_obj[[assay]])
  retained <- non_tcr_variable_features(before)
  if (length(retained) < 3L) stop("Fewer than three non-TCR variable features remain for ", stage)
  SeuratObject::VariableFeatures(seurat_obj[[assay]]) <- retained
  present <- tcr_genes_in_features(rownames(seurat_obj[[assay]]))
  audit <- data.frame(
    policy_version = rep(tcr_feature_policy$version, length(present)),
    stage = rep(stage, length(present)), assay = rep(assay, length(present)),
    gene = present, was_variable_feature = present %in% before,
    excluded_from_variable_features_and_PCA = rep(TRUE, length(present)),
    expression_retained = rep(TRUE, length(present))
  )
  record <- list(policy = tcr_feature_policy, stage = stage, assay = assay,
    excluded_genes_present = present, removed_variable_features = setdiff(before, retained),
    variable_features_before = before, pca_features = retained)
  if (is.null(seurat_obj@misc$tcr_feature_exclusion)) seurat_obj@misc$tcr_feature_exclusion <- list()
  seurat_obj@misc$tcr_feature_exclusion[[stage]] <- record
  dir.create(audit_dir, recursive = TRUE, showWarnings = FALSE)
  stem <- paste0("tcr_feature_exclusion_", gsub("[^A-Za-z0-9_-]", "_", stage))
  write.csv(audit, file.path(audit_dir, paste0(stem, ".csv")), row.names = FALSE)
  saveRDS(record, file.path(audit_dir, paste0(stem, ".rds")))
  message("[TCR] ", tcr_feature_policy$version, ": removed ", length(setdiff(before, retained)),
    " variable features at ", stage, "; retained ", length(retained), " PCA features")
  seurat_obj
}
