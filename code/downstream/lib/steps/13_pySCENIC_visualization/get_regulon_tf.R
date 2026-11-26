# ---------------------------------------------------------------------------
# SOX4 target relationship visualizations
# ---------------------------------------------------------------------------

# Extract the TF symbol prefix from pySCENIC regulon names such as SOX4(+),
# SOX4(-), or SOX4_extended(+).
get_regulon_tf <- function(regulons) {
  sub("_extended$", "", sub("\\(.*$", "", regulons))
}
