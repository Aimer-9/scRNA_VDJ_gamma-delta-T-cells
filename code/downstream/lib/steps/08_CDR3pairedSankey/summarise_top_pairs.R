summarise_top_pairs <- function(paired_cdr3) {
  paired_cdr3 %>%
    group_by(sample_name, group, TRD, TRG) %>%
    tally() %>%
    group_by(sample_name) %>%
    mutate(percent = n / sum(n) * 100) %>%
    slice_max(order_by = percent, n = top_pair_n_per_sample) %>%
    ungroup()
}
