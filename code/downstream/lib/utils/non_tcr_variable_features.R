non_tcr_variable_features <- function(features) {
  features[!features %in% tcr_genes_in_features(features)]
}
