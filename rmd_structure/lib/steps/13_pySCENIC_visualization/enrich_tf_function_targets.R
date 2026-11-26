enrich_tf_function_targets <- function(targets, universe, gene_sets, min_genes = 10L, max_genes = 1000L, min_targets = 5L) {
  universe <- unique(universe)
  rows <- list()
  for (tf in names(targets)) {
    genes <- intersect(setdiff(targets[[tf]], tf), universe)
    for (pathway in names(gene_sets)) {
      set <- intersect(gene_sets[[pathway]], universe)
      overlap <- intersect(genes, set)
      status <- if (length(genes) < min_targets) "Too few motif-pruned targets" else if (length(set) < min_genes || length(set) > max_genes)
        "Pathway outside gene-count limits" else "OK"
      rows[[length(rows)+1L]] <- data.frame(tf = tf, pathway = pathway, n_targets = length(genes),
        n_pathway_genes = length(set), n_universe = length(universe), overlap = length(overlap),
        gene_ratio = if (length(genes)) length(overlap)/length(genes) else NA_real_,
        p_value = if (status == "OK") stats::phyper(length(overlap)-1, length(set), length(universe)-length(set), length(genes), lower.tail=FALSE) else NA_real_,
        overlapping_genes = paste(overlap, collapse = ";"), status = status, stringsAsFactors = FALSE)
    }
  }
  data <- do.call(rbind, rows)
  data$fdr <- stats::p.adjust(data$p_value, method = "BH")
  data
}
