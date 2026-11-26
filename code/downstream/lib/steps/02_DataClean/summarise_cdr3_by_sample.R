summarise_cdr3_by_sample <- function(annotation, count_col = "n") {
  annotation %>%
    group_by(sample_name, chain, cdr3, group) %>%
    summarise(total_umis = sum(umis), n = n(), .groups = "drop_last") %>%
    group_by(sample_name, chain) %>%
    mutate(percent = n / sum(n) * 100) %>%
    arrange(sample_name, chain, desc(.data[[count_col]])) %>%
    mutate(rank = row_number()) %>%
    ungroup()
}
