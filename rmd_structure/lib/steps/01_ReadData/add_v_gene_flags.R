# These per-barcode flags describe V genes in the supplied annotations;
# they are attached before nonproductive contig rows are removed.
add_v_gene_flags <- function(annotation) {
    annotation %>% group_by(barcode) %>% mutate(Vd1 = ifelse(v_gene_columns["Vd1"] %in% v_gene, "true",
        "false"), Vd2 = ifelse(v_gene_columns["Vd2"] %in% v_gene, "true", "false"), Vd3 = ifelse(v_gene_columns["Vd3"] %in%
        v_gene, "true", "false"), Vg2 = ifelse(v_gene_columns["Vg2"] %in% v_gene, "true", "false"), Vg3 = ifelse(v_gene_columns["Vg3"] %in%
        v_gene, "true", "false"), Vg4 = ifelse(v_gene_columns["Vg4"] %in% v_gene, "true", "false"), Vg5 = ifelse(v_gene_columns["Vg5"] %in%
        v_gene, "true", "false"), Vg8 = ifelse(v_gene_columns["Vg8"] %in% v_gene, "true", "false"), Vg9 = ifelse(v_gene_columns["Vg9"] %in%
        v_gene, "true", "false")) %>% ungroup()
}
