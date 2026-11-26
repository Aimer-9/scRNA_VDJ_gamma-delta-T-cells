make_hallmark_term2gene <- function() {
  msigdbr(species = "Homo sapiens", category = "H") %>%
    dplyr::select(gs_name, gene_symbol)
}
