summarise_cdr3_frequency <- function(annotation, group_columns, top_n = top_cdr3_n) {
  annotation %>%
    group_by(across(all_of(c(group_columns, "chain", "cdr3")))) %>%
    summarise(sum_umis = sum(umis), n = n(), .groups = "drop_last") %>%
    group_by(across(all_of(c(group_columns, "chain")))) %>%
    mutate(percent = n / sum(n) * 100) %>%
    arrange(desc(percent), .by_group = TRUE) %>%
    slice_head(n = top_n) %>%
    mutate(rank = row_number()) %>%
    ungroup()
}
