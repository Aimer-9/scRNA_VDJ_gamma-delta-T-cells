# pySCENIC commonly names regulons as TF(+), TF(-), or TF_extended(+).
# Match annotations by the TF prefix and prefer a positive regulon when both
# positive and negative regulons are available.
match_curated_regulons <- function(annotations, regulon_names) {
  regulon_index <- tibble(
    regulon = regulon_names,
    tf = sub("_extended$", "", sub("\\(.*$", "", regulon_names)),
    positive = grepl("\\(\\+\\)$", regulon_names),
    extended = grepl("_extended", regulon_names)
  ) %>%
    arrange(tf, desc(positive), extended, regulon)

  matched <- regulon_index %>%
    filter(tf %in% annotations$tf) %>%
    distinct(tf, .keep_all = TRUE) %>%
    transmute(
      tf,
      matched_regulon = regulon,
      regulon_sign = case_when(
        grepl("\\(\\+\\)$", regulon) ~ "+",
        grepl("\\(-\\)$", regulon) ~ "-",
        TRUE ~ NA_character_
      )
    )

  annotations %>%
    left_join(matched, by = "tf") %>%
    mutate(detected = !is.na(matched_regulon))
}
