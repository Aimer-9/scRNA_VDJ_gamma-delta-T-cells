make_shared_cdr3_table <- function(annotation, group_column, group_levels) {
  group_values <- get_present_levels(annotation[[group_column]], group_levels)
  top_cdr3 <- summarise_top_cdr3(annotation, group_column, group_levels)

  expand_grid(Var1 = group_values, Var2 = group_values) %>%
    mutate(
      inter_trd = map2_int(
        Var1,
        Var2,
        ~ count_shared_cdr3(top_cdr3, group_values, "TRD", .x, .y)
      ),
      inter_trg = map2_int(
        Var1,
        Var2,
        ~ count_shared_cdr3(top_cdr3, group_values, "TRG", .x, .y)
      ),
      Var1 = factor(Var1, levels = group_values),
      Var2 = factor(Var2, levels = group_values)
    )
}
