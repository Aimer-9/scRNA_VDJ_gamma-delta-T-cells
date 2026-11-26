tcr_genes_in_features <- function(features) {
  symbols <- toupper(as.character(features))
  matched <- Reduce(`|`, lapply(tcr_feature_policy$patterns, grepl, x = symbols, perl = TRUE))
  matched[is.na(matched)] <- FALSE
  if (length(symbols) && all(grepl("^ENSG[0-9]+(\\.[0-9]+)?$", symbols))) {
    stop("TCR feature exclusion requires gene symbols; map Ensembl IDs before dimensionality reduction")
  }
  unique(features[matched])
}
