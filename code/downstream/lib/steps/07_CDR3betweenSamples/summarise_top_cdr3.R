summarise_top_cdr3 <- function(annotation, group_column, group_levels, top_n = top_cdr3_n) {
  annotation %>%
    group_by(.data[[group_column]], chain, cdr3) %>%
    summarise(n = n(), .groups = "drop") %>%
    group_by(.data[[group_column]], chain) %>%
    arrange(desc(n), .by_group = TRUE) %>%
    slice_head(n = top_n) %>%
    ungroup() %>%
    mutate(
      group_value = factor(
        as.character(.data[[group_column]]),
        levels = get_present_levels(annotation[[group_column]], group_levels)
      )
    )
}
