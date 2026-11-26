read_or_make_pair_rank_metadata <- function(paired_ranked) {
  # Pair ranks are deterministic for a fixed paired CDR3 input and eligibility
  # rule. Reuse the cache unless force mode explicitly requests a rebuild.
  if (output_files_exist(pair_rank_metadata_rds) && !force_ranked_rds) {
    message("[SKIP] Existing paired clone rank metadata RDS: ", pair_rank_metadata_rds)
    return(read_rds_checked(pair_rank_metadata_rds, "paired clone rank metadata RDS"))
  }
  if (output_files_exist(pair_rank_metadata_rds) && force_ranked_rds) {
    message("[FORCE] Rebuilding paired clone rank metadata: ", pair_rank_metadata_rds)
  }
  pair_rank_metadata <- make_pair_rank_metadata(paired_ranked)
  save_pair_rank_metadata(pair_rank_metadata)
  pair_rank_metadata
}
