run_hallmark_enrich <- function(gene_list, term2gene) {
  enricher(
    gene = gene_list,
    TERM2GENE = term2gene,
    pvalueCutoff = 0.1
  )
}
