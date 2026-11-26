# Preserve existing checkpoint labels when using the current Memory Vd2 name.
normalise_cell_type_values <- function(values) {
  values <- as.character(values)
  values[!is.na(values) & values == "Effector Memory Vd2"] <- "Memory Vd2"
  values
}
