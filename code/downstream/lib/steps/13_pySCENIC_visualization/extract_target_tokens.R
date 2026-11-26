# pySCENIC ctx output differs slightly by version. TargetGenes is often a
# serialized Python list of target tuples, but it may also be a simpler string.
# This parser intentionally keeps only plausible gene symbols and removes
# common serialization words/numbers.
extract_target_tokens <- function(values) {
  text <- paste(values, collapse = " ")
  hits <- gregexpr("[A-Za-z][A-Za-z0-9._-]*", text, perl = TRUE)
  tokens <- regmatches(text, hits)[[1]]
  tokens <- unique(tokens)
  tokens <- tokens[!tokens %in% c(
    "NA", "NaN", "None", "True", "False", "TargetGenes", "Regulon",
    "MotifID", "Annotation", "NES", "AUC", "Context", "Enrichment",
    "MotifSimilarityQvalue", "OrthologousIdentity", "RankAtMax", "MotifID",
    "FeatureID", "TF", "gene", "genes", "target", "targets"
  )]
  tokens <- tokens[!grepl("^[0-9.]+$", tokens)]
  tokens <- tokens[!grepl("^(cisbp|transfac|jaspar|hocomoco|taipale|swissregulon|metacluster)", tokens, ignore.case = TRUE)]
  tokens <- tokens[!grepl("^[A-Za-z]+[.][.][.][0-9]+$", tokens)]
  tokens
}
