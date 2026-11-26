rank_paired_clones <- function(paired_single) {
    pair_rank <- paired_single %>% group_by(TRD, TRG) %>% summarise(n = n_distinct(barcode), clone_groups = list(unique(as.character(group))),
        .groups = "drop") %>% filter(map_lgl(clone_groups, ~all(required_top_clone_groups %in% .x))) %>%
        select(-clone_groups) %>% arrange(desc(n), TRD, TRG) %>% mutate(rank = row_number())
    paired_single %>% left_join(pair_rank, by = c("TRD", "TRG"))
}
