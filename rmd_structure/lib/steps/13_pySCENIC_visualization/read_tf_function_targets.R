# Read only motif-pruned targets: loom membership, then explicit TargetGenes CSV fields.
read_tf_function_targets <- function(loom_path, regulons_csv, selection) {
  loom <- hdf5r::H5File$new(loom_path, mode = "r")
  on.exit(loom$close_all(), add = TRUE)
  gene_path <- c("row_attrs/Gene", "row_attrs/GeneName", "row_attrs/gene_names")
  gene_path <- gene_path[vapply(gene_path, loom$exists, logical(1))][1]
  if (is.na(gene_path)) stop("AUCell loom needs row gene identifiers for the enrichment background")
  genes <- decode_hdf5_strings(loom[[gene_path]][])
  if (anyNA(genes) || anyDuplicated(genes) || any(!nzchar(genes))) stop("Loom gene identifiers must be unique and nonmissing")
  targets <- setNames(rep(list(character()), nrow(selection)), selection$tf)
  source <- rep("No motif-pruned targets available", nrow(selection))
  if (loom$exists("row_attrs/Regulons")) {
    raw <- loom[["row_attrs/Regulons"]][]
    membership <- if (is.list(raw) && !is.data.frame(raw)) do.call(cbind, raw) else as.matrix(raw)
    if (nrow(membership) != length(genes) && ncol(membership) == length(genes)) membership <- t(membership)
    if (nrow(membership) != length(genes)) stop("Regulon membership does not match loom genes")
    for (i in seq_len(nrow(selection))) {
      regulon <- selection$regulon[i]
      if (!is.na(regulon) && regulon %in% colnames(membership)) {
        targets[[i]] <- genes[is.finite(membership[, regulon]) & membership[, regulon] > 0]
        source[i] <- "Motif-pruned loom /row_attrs/Regulons"
      }
    }
  }
  missing <- which(!is.na(selection$regulon) & lengths(targets) == 0)
  if (length(missing) && file.exists(regulons_csv)) {
    header <- readLines(regulons_csv, n = 6, warn = FALSE)
    start <- grep("TargetGenes|target_genes|targetGenes|Targets", header)[1]
    if (!is.na(start)) {
      csv <- utils::read.csv(regulons_csv, skip = start - 1L, check.names = FALSE, stringsAsFactors = FALSE)
      target_col <- which(names(csv) %in% c("TargetGenes", "target_genes", "targetGenes", "Targets"))[1]
      tf_col <- which(names(csv) %in% c("TF", "tf", "Regulon", "regulon"))[1]
      if (is.na(tf_col) && ncol(csv) && any(csv[[1]] == "TF", na.rm = TRUE)) tf_col <- 1L
      context_col <- which(names(csv) %in% c("Context", "context"))[1]
      if (!is.na(target_col) && !is.na(tf_col)) for (i in missing) {
        labels <- as.character(csv[[tf_col]])
        keep <- labels == selection$regulon[i]
        if (!is.na(context_col)) {
          sign <- if (grepl("\\(\\+\\)$", selection$regulon[i])) "activating" else "repressing"
          keep <- keep | (labels == selection$tf[i] & grepl(paste0("['\"]", sign, "['\"]"), csv[[context_col]]))
        }
        keep[is.na(keep)] <- FALSE
        if (any(keep)) {
          targets[[i]] <- intersect(genes, extract_target_tokens(as.character(csv[[target_col]][keep])))
          if (length(targets[[i]])) source[i] <- "Motif-pruned CSV explicit TargetGenes"
        }
      }
    }
  }
  selection$target_source <- source
  selection$n_targets <- lengths(targets)
  list(targets = targets, universe = genes, status = selection)
}
