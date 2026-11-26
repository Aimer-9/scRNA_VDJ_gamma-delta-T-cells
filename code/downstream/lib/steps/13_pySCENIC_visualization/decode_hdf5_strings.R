# hdf5r may return fixed-length HDF5 strings with padding; convert them to
# ordinary trimmed R character vectors before matching cell IDs.
decode_hdf5_strings <- function(values) {
  trimws(as.character(as.vector(values)))
}
