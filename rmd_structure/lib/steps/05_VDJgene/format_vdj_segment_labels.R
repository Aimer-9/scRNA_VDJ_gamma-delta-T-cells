# Format display labels only; annotation columns and grouping keys stay unchanged.
format_vdj_segment_labels <- function(genes) {
  labels <- as.character(genes)
  greek <- c(A = "α", B = "β", D = "δ", G = "γ")
  for (chain in names(greek)) {
    for (segment in c("V", "D", "J", "C")) {
      labels <- sub(paste0("^TR", chain, segment), paste0(segment, greek[[chain]]), labels)
    }
  }
  sub("/DV", "/Vδ", labels, fixed = TRUE)
}
