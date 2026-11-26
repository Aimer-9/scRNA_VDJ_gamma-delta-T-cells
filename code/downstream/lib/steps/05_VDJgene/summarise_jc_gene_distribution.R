summarise_jc_gene_distribution <- function(annotation) {
  annotation %>%
    group_by(chain, group, j_gene, c_gene) %>%
    tally() %>%
    group_by(chain, group) %>%
    mutate(per = round(n / sum(n) * 100, digits = 2)) %>%
    arrange(chain, group, desc(per)) %>%
    ungroup()
}
