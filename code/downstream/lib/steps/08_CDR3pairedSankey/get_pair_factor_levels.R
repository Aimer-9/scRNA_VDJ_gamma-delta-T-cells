get_pair_factor_levels <- function(top_pairs, pair_column) {
  top_pairs %>%
    group_by(.data[[pair_column]]) %>%
    summarise(total_percent = sum(percent), .groups = "drop") %>%
    arrange(desc(total_percent)) %>%
    pull(.data[[pair_column]])
}
