# HDF5 files begin with a fixed eight-byte signature. Checking it here gives
# a useful message when a failed AUCell command leaves text, gzip data, or a
# truncated file named auc_mtx.loom.
validate_hdf5_signature <- function(path) {
  connection <- file(path, open = "rb")
  on.exit(close(connection), add = TRUE)
  signature <- readBin(connection, what = "raw", n = 8L)
  hdf5_signature <- as.raw(c(0x89, 0x48, 0x44, 0x46, 0x0d, 0x0a, 0x1a, 0x0a))
  if (identical(signature, hdf5_signature)) {
    return(invisible(TRUE))
  }

  if (length(signature) >= 2L && identical(signature[1:2], as.raw(c(0x1f, 0x8b)))) {
    stop(
      "AUCell output is gzip-compressed, not a directly readable loom file: ", path, "\n",
      "Decompress it first or rerun pySCENIC AUCell with an uncompressed .loom output.",
      call. = FALSE
    )
  }

  preview_connection <- file(path, open = "rb")
  on.exit(close(preview_connection), add = TRUE)
  preview_raw <- readBin(preview_connection, what = "raw", n = 160L)
  preview_bytes <- as.integer(preview_raw)
  preview <- paste0(
    vapply(
      preview_bytes,
      function(byte) if (byte == 9L || (byte >= 32L && byte <= 126L)) intToUtf8(byte) else " ",
      character(1)
    ),
    collapse = ""
  )
  preview <- trimws(preview)
  preview_message <- if (nzchar(preview)) paste0("\nFile begins with: ", preview) else ""
  stop(
    "AUCell output is not an HDF5/loom file: ", path, preview_message, "\n",
    "Inspect pyscenic_10k/logs/pyscenic_aucell.log, remove the invalid ",
    "auc_mtx.loom, and rerun code/downstream/12_pySCENIC.sh.",
    call. = FALSE
  )
}
