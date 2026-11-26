load_tf_function_gene_sets <- function(gene_sets = NULL, gmt_files = character()) {
  if (is.null(gene_sets)) {
    environment <- new.env(parent = emptyenv())
    utils::data("hall50", package = "SeuratExtend", envir = environment)
    if (!exists("hall50", envir = environment, inherits = FALSE)) stop("Supply tf_function_gene_sets or install SeuratExtend Hallmark data")
    gene_sets <- environment$hall50$human
  }
  if (!is.list(gene_sets) || !length(gene_sets) || is.null(names(gene_sets)) ||
      anyNA(names(gene_sets)) || any(!nzchar(names(gene_sets))) || anyDuplicated(names(gene_sets)))
    stop("Functional gene sets must be a uniquely named list of gene-symbol vectors")
  for (path in gmt_files) {
    if (!file.exists(path)) stop("Missing GO/Reactome GMT: ", path)
    fields <- strsplit(readLines(path, warn = FALSE), "\t", fixed = TRUE)
    for (entry in fields) {
      if (length(entry) < 3L) next
      name <- entry[1]
      if (name %in% names(gene_sets)) stop("Duplicate functional pathway identifier: ", name)
      gene_sets[[name]] <- entry[-c(1,2)]
    }
  }
  lapply(gene_sets, function(x) unique(as.character(x[!is.na(x) & nzchar(x)])))
}
