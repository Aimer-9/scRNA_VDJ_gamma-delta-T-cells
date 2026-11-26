# Frozen symbol-based definition. Change the version when changing membership rules.
tcr_feature_policy <- list(
  version = "human_tcr_features_v1.0.0",
  symbol_normalization = "uppercase for matching; retain original feature names",
  patterns = c(
    segments = "^TR[ABDG][VDJ][0-9]+[A-Z0-9./-]*$",
    joining_pseudogenes = "^TR[ABDG]JP[0-9]*[A-Z0-9./-]*$",
    constants = "^TR(AC|BC[12]|DC|GC[12])$"
  )
)
