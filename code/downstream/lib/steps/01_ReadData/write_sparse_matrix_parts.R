# Matrix Market files do not retain dimension names: save gene and barcode
# files alongside the sparse counts so a reused cache can be reconstructed.
write_sparse_matrix_parts <- function(counts, prefix, out_dir, overwrite = FALSE) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  output_paths <- file.path(out_dir, paste0(prefix, c(".mtx", "_genes.csv", "_barcodes.csv")))
  if (output_files_exist(output_paths) && !overwrite) {
    message("[SKIP] Existing sparse matrix parts: ", paste(output_paths, collapse = ", "))
    return(invisible(NULL))
  } else if (output_files_exist(output_paths) && overwrite) {
    message("[FORCE] Rebuilding sparse matrix parts: ", paste(output_paths, collapse = ", "))
  }
  writeMM(counts, output_paths[1])
  write.csv(
    data.frame(gene = rownames(counts)),
    output_paths[2],
    row.names = FALSE
  )
  write.csv(
    data.frame(barcode = colnames(counts)),
    output_paths[3],
    row.names = FALSE
  )
}
