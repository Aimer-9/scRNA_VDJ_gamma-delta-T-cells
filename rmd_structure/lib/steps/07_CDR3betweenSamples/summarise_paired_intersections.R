# Exact intersections: a clone shared by A/B/C is counted once in A/B/C, not again in A/B.
summarise_paired_intersections <- function(summary, set_order) {
  membership <- summary$membership
  if (!nrow(membership)) return(data.frame(intersection = character(), members = character(),
    degree = integer(), clonotypes = integer()))
  sets <- c(intersect(set_order, summary$totals$set), setdiff(summary$totals$set, set_order))
  pattern <- vapply(split(membership$set, membership$clonotype), function(x)
    paste(sets[sets %in% x], collapse = ";"), character(1))
  counts <- sort(table(pattern), decreasing = TRUE)
  members <- names(counts)
  data.frame(intersection = paste0("I", seq_along(counts)), members = members,
    degree = lengths(strsplit(members, ";", fixed = TRUE)), clonotypes = as.integer(counts),
    stringsAsFactors = FALSE)
}
