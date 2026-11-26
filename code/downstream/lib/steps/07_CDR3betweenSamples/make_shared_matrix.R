make_shared_matrix <- function(shared_table, value_column) {
  shared_table %>%
    select(Var1, Var2, all_of(value_column)) %>%
    pivot_wider(names_from = Var2, values_from = all_of(value_column)) %>%
    column_to_rownames("Var1") %>%
    as.matrix()
}
