make_doublet_receptor_audit <- function(metadata, max_trd = 2L, max_trg = 2L) {
  required <- c("orig.ident", "sample_name", "trd", "trg", "scDblFinder.score", "scDblFinder.class")
  if (!all(required %in% names(metadata))) stop("Missing doublet/receptor audit columns")
  data <- as.data.frame(metadata)
  data$cell_id <- rownames(metadata)
  data$sample_id <- as.character(data$orig.ident)
  data$sample_name <- as.character(data$sample_name)
  data$doublet_score <- as.numeric(data$scDblFinder.score)
  data$doublet_class <- as.character(data$scDblFinder.class)
  if (anyNA(data[, c("trd", "trg", "doublet_class")]) ||
      any(data$trd < 0 | data$trg < 0) || any(!is.finite(data$doublet_score)) ||
      any(!data$doublet_class %in% c("singlet", "doublet"))) {
    stop("Invalid chain counts or missing/nonfinite doublet results")
  }
  data$receptor_presence_pass <- data$trd > 0 | data$trg > 0
  data$chain_limit_pass <- data$trd <= max_trd & data$trg <= max_trg
  data$receptor_filter_pass <- data$receptor_presence_pass & data$chain_limit_pass
  data$receptor_filter_status <- ifelse(!data$receptor_presence_pass, "No TRD/TRG",
    ifelse(!data$chain_limit_pass, "Excess chains", "Receptor filter passed"))
  data$trd_category <- factor(ifelse(data$trd > 2L, "3+", as.character(data$trd)), levels = c("0", "1", "2", "3+"))
  data$trg_category <- factor(ifelse(data$trg > 2L, "3+", as.character(data$trg)), levels = c("0", "1", "2", "3+"))
  data$chain_filter_rule <- paste0("trd <= ", max_trd, " & trg <= ", max_trg)
  data$doublet_action <- "Predicted class recorded; doublets not removed by this step"
  data
}
