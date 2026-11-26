count_shared_cdr3 <- function(top_cdr3, group_values, chain_name, group_a, group_b) {
  set_a <- top_cdr3 %>%
    filter(chain == chain_name, group_value == group_a) %>%
    pull(cdr3)
  set_b <- top_cdr3 %>%
    filter(chain == chain_name, group_value == group_b) %>%
    pull(cdr3)
  length(intersect(set_a, set_b))
}
