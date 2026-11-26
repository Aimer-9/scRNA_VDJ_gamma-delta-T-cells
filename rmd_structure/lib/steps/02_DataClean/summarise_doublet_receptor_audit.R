summarise_doublet_receptor_audit <- function(audit) {
  safe_rho <- function(x, y) {
    if (length(x) < 3L || length(unique(x)) < 2L || length(unique(y)) < 2L) return(NA_real_)
    suppressWarnings(stats::cor(x, y, method = "spearman"))
  }
  samples <- audit |>
    dplyr::group_by(sample_id, sample_name) |>
    dplyr::summarise(
      cells_scored = dplyr::n(), predicted_doublets = sum(doublet_class == "doublet"),
      predicted_singlets = sum(doublet_class == "singlet"),
      percent_predicted_doublets = 100 * predicted_doublets / cells_scored,
      receptor_filter_removed = sum(!receptor_filter_pass),
      percent_receptor_filter_removed = 100 * receptor_filter_removed / cells_scored,
      rho_TRD_vs_doublet_score = safe_rho(trd, doublet_score),
      rho_TRG_vs_doublet_score = safe_rho(trg, doublet_score),
      rho_total_chains_vs_doublet_score = safe_rho(trd + trg, doublet_score),
      doublet_action = dplyr::first(doublet_action), .groups = "drop"
    )
  outcomes <- audit |>
    dplyr::group_by(sample_id, sample_name, receptor_filter_status, doublet_class) |>
    dplyr::summarise(cells = dplyr::n(), median_doublet_score = median(doublet_score), .groups = "drop") |>
    dplyr::left_join(dplyr::select(samples, sample_id, cells_scored), by = "sample_id") |>
    dplyr::mutate(percent_of_sample = 100 * cells / cells_scored)
  combinations <- audit |>
    dplyr::group_by(sample_id, sample_name, trd_category, trg_category) |>
    dplyr::summarise(
      cells = dplyr::n(), median_doublet_score = median(doublet_score),
      predicted_doublets = sum(doublet_class == "doublet"),
      percent_predicted_doublets = 100 * predicted_doublets / cells, .groups = "drop"
    ) |>
    dplyr::left_join(dplyr::select(samples, sample_id, cells_scored), by = "sample_id") |>
    dplyr::mutate(percent_of_sample = 100 * cells / cells_scored)
  exact_counts <- audit |>
    dplyr::group_by(sample_id, sample_name, trd, trg, doublet_class) |>
    dplyr::summarise(cells = dplyr::n(), median_doublet_score = median(doublet_score), .groups = "drop")
  list(samples = samples, outcomes = outcomes, combinations = combinations, exact_counts = exact_counts)
}
