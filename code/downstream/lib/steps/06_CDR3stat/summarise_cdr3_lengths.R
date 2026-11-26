# Contig percentages within the requested grouping x VDJ lineage x chain.
summarise_cdr3_lengths <- function(annotation, group_column = "sample_name") {
  group_column <- match.arg(group_column, c("sample_name", "cell_type"))
  groups <- if (group_column == "sample_name") c("sample_name", "group") else "cell_type"
  if (!all(groups %in% names(annotation))) stop("Missing CDR3 length grouping metadata: ", group_column)
  data <- add_trd_type(annotation)
  if (group_column == "cell_type") {
    # A lineage panel must agree with both annotated cell type and VDJ recovery.
    named_vd1 <- grepl("vd1", as.character(data$cell_type), ignore.case = TRUE)
    named_vd2 <- grepl("vd2", as.character(data$cell_type), ignore.case = TRUE)
    matching <- (named_vd1 & !named_vd2 & data$trd_type == "Vd1") |
      (named_vd2 & !named_vd1 & data$trd_type == "Vd2")
    data <- data[matching, , drop = FALSE]
    # A second delta contig from another V gene must not enter Vd1/Vd2 lengths.
    matching_delta <- !is.na(data$v_gene) &
      ((data$trd_type == "Vd1" & grepl("(^|[^[:alnum:]])TRDV1($|[^[:alnum:]])", data$v_gene)) |
       (data$trd_type == "Vd2" & grepl("(^|[^[:alnum:]])TRDV2($|[^[:alnum:]])", data$v_gene)))
    data <- data[data$chain == "TRG" | matching_delta, , drop = FALSE]
  }
  data %>%
    group_by(across(all_of(c(groups, "trd_type", "chain", "cdr3_length", "count_basis")))) %>%
    summarise(n = n(), .groups = "drop") %>%
    group_by(across(all_of(c(groups, "trd_type", "chain")))) %>%
    mutate(total_contigs = sum(n), prop = 100 * n / total_contigs) %>%
    ungroup()
}
