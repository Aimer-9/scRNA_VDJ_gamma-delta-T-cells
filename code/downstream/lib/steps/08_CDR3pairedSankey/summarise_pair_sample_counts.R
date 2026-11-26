summarise_pair_sample_counts <- function(top_pairs, group_columns) {
  top_pairs %>%
    group_by(across(all_of(group_columns))) %>%
    summarise(sample_n = length(unique(sample_name)), .groups = "drop") %>%
    arrange(desc(sample_n))
}
