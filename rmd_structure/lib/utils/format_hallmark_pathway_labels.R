# Display-only formatting; canonical gene-set IDs remain in scores and CSVs.
format_hallmark_pathway_labels <- function(x) {
  sub("^HALLMARK_", "", x)
}
