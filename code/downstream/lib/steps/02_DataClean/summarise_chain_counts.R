summarise_chain_counts <- function(annotation) {
  annotation %>%
    group_by(barcode, sample_name, group) %>%
    summarise(
      trd = sum(chain == "TRD"),
      trg = sum(chain == "TRG"),
      .groups = "drop"
    )
}
