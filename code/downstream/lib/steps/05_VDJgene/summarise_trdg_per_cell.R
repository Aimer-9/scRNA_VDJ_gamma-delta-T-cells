summarise_trdg_per_cell <- function(annotation) {
  annotation %>%
    group_by(barcode, group) %>%
    summarise(
      n_trd = sum(chain == "TRD"),
      n_trg = sum(chain == "TRG"),
      .groups = "drop"
    ) %>%
    group_by(n_trd, n_trg, group) %>%
    tally() %>%
    group_by(group) %>%
    mutate(per = round(n / sum(n) * 100, digits = 2)) %>%
    ungroup()
}
