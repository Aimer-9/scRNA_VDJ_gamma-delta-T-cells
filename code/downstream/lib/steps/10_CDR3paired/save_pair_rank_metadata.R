save_pair_rank_metadata <- function(pair_rank_metadata) {
  # Save both RDS and CSV: RDS is used by the script for exact types/factors,
  # while CSV gives an inspectable table for troubleshooting clone-rank joins.
  if (force_ranked_rds) {
    saveRDS(pair_rank_metadata, pair_rank_metadata_rds)
    readr::write_csv(pair_rank_metadata, trdg_pair_rank_metadata_csv)
    message("[FORCE] Saved paired clone rank metadata RDS: ", pair_rank_metadata_rds)
    message("[FORCE] Saved paired clone rank metadata CSV: ", trdg_pair_rank_metadata_csv)
  } else {
    save_rds_if_missing(
      pair_rank_metadata,
      pair_rank_metadata_rds,
      "paired clone rank metadata RDS"
    )
    write_csv_if_missing(
      pair_rank_metadata,
      trdg_pair_rank_metadata_csv,
      "paired clone rank metadata CSV"
    )
  }
}
