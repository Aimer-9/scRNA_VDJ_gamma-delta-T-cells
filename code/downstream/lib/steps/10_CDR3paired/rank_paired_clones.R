rank_paired_clones <- function(paired_single) {
  # Rank exact TRD+TRG pairs by the number of cells carrying that same paired
  # receptor. A pair is eligible for top-rank display only if the exact same
  # TRD+TRG pair appears in Unexpanded, ZOL, and PAN. Blank and MSH2 are optional
  # extra groups, but cannot make a pair eligible by themselves.
  pair_rank <- paired_single %>%
    group_by(TRD, TRG) %>%
    summarise(
      n = n_distinct(barcode),
      clone_groups = list(unique(as.character(group))),
      .groups = "drop"
    ) %>%
    filter(map_lgl(clone_groups, ~all(required_top_clone_groups %in% .x))) %>%
    select(-clone_groups) %>%
    arrange(desc(n), TRD, TRG) %>%
    mutate(rank = row_number())
  paired_single %>%
    left_join(pair_rank, by = c("TRD", "TRG"))
}
