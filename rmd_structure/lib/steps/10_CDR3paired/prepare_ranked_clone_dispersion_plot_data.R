prepare_ranked_clone_dispersion_plot_data <- function(dispersion_table, top_n = top_rank_n) {
    if (nrow(dispersion_table) == 0) {
        return(tibble())
    }
    dispersion_table %>% filter(is_ranked_pair, !is.na(pair_rank), pair_rank <= top_n) %>% arrange(pair_rank) %>%
        mutate(clone_label = paste0("R", pair_rank), clone_label = factor(clone_label, levels = paste0("R",
            seq_len(top_n))))
}
