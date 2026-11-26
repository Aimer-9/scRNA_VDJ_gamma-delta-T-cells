choose_top_vd2_pairs <- function(paired_ranked, target_cells = toprank_target_cells) {
    top_pairs <- paired_ranked %>% filter(!is.na(rank), !group %in% excluded_shared_pair_groups, str_detect(as.character(cell_type),
        "Vd2")) %>% group_by(TRD, TRG) %>% summarise(n_cells = n_distinct(barcode), n_group = n_distinct(group),
        n_sample = n_distinct(sample_name), rank = min(rank), .groups = "drop") %>% arrange(desc(n_cells),
        rank, TRD, TRG) %>% mutate(top_pair_rank = row_number(), cumulative_cells = cumsum(n_cells))
    if (nrow(top_pairs) == 0) {
        stop("No single-pair Vd2 TRD/TRG records available for top-pair Monocle3 subset.")
    }
    selected_n <- which(top_pairs$cumulative_cells >= target_cells)[1]
    if (is.na(selected_n)) {
        selected_n <- nrow(top_pairs)
    }
    top_pairs %>% slice_head(n = selected_n)
}
