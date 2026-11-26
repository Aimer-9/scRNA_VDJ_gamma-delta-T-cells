write_package_record <- function(package, installed_packages) {
  record <- installed_packages[package, , drop = FALSE]
  fields <- c(
    paste0("      \"Package\": ", json_string(package)),
    paste0("      \"Version\": ", json_string(record[, "Version"]))
  )
  repository <- if ("Repository" %in% colnames(record)) record[, "Repository"] else NA_character_
  if (!is.na(repository) && nzchar(repository)) {
    fields <- c(fields, paste0("      \"Repository\": ", json_string(repository)))
  }
  paste0(
    "    \"", json_escape(package), "\": {\n",
    paste(fields, collapse = ",\n"),
    "\n    }"
  )
}
