write_csv_field <- function(values, connection) {
  write.table(
    values,
    file = connection,
    sep = ",",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE,
    append = TRUE
  )
}
