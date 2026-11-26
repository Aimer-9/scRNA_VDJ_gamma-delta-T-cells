read_sox4_regulon_targets <- function(regulons_csv, sox4_regulon) {
  if (is.na(sox4_regulon) || !file.exists(regulons_csv) || file.info(regulons_csv)$size == 0) {
    return(tibble(target = character(), source = character()))
  }

  regulons <- suppressMessages(readr::read_csv(
    regulons_csv,
    show_col_types = FALSE,
    col_types = readr::cols(.default = readr::col_character())
  ))
  regulon_col <- intersect(
    c(
      "Regulons", "Regulon", "regulon", "regulons", "TF", "tf",
      "TranscriptionFactor", "transcription_factor", "module", "Module"
    ),
    colnames(regulons)
  )[1]
  target_col <- intersect(
    c(
      "TargetGenes", "Target_Genes", "target_genes", "targetGenes",
      "targets", "Targets", "genes", "Genes", "gene", "Gene",
      "EnrichedGenes", "enriched_genes"
    ),
    colnames(regulons)
  )[1]
  enrichment_cols <- grep("^Enrichment", colnames(regulons), value = TRUE)

  if (is.na(regulon_col)) {
    sox4_rows <- regulons %>%
      filter(if_any(everything(), ~ grepl("SOX4", .x, fixed = TRUE)))
  } else {
    sox4_rows <- regulons %>%
      filter(.data[[regulon_col]] == sox4_regulon | get_regulon_tf(.data[[regulon_col]]) == "SOX4")
  }

  if (nrow(sox4_rows) == 0L) {
    message(
      "[SKIP] No SOX4 rows found in ", regulons_csv,
      ". Columns: ", paste(colnames(regulons), collapse = ", ")
    )
    return(tibble(target = character(), source = character()))
  }

  if (is.na(target_col)) {
    if (length(enrichment_cols) > 0L) {
      message(
        "[INFO] Using pySCENIC enrichment columns as target-gene source in ",
        regulons_csv, ": ", paste(enrichment_cols, collapse = ", ")
      )
      target_values <- unlist(sox4_rows[, enrichment_cols, drop = FALSE], use.names = FALSE)
    } else {
      message(
        "[WARN] Could not identify target-gene column in ", regulons_csv,
        ". Columns: ", paste(colnames(regulons), collapse = ", "),
        ". Falling back to SOX4 row text parsing."
      )
      target_values <- apply(sox4_rows, 1, paste, collapse = " ")
    }
  } else {
    target_values <- sox4_rows[[target_col]]
  }

  tibble(
    target = extract_target_tokens(target_values),
    source = "regulons_csv"
  ) %>%
    filter(target != "SOX4")
}
