# Count final annotated cells; keep both conditional percentages explicit.
summarise_celltype_cellcycle <- function(metadata, by_sample = FALSE,
    type_order = cell_type_levels, phase_order = c("G1", "S", "G2M")) {
  required <- c("cell_type", "Phase", if (by_sample) "sample_name")
  if (!all(required %in% names(metadata))) stop("Cell-cycle statistics require: ", paste(required, collapse = ", "))
  if (!nrow(metadata)) stop("No annotated cells for cell-cycle statistics")
  if (by_sample) {
    sample <- as.character(metadata$sample_name)
    sample[is.na(sample) | !nzchar(sample)] <- "Unassigned"
    order <- c(intersect(sample_name_levels, unique(sample)), sort(setdiff(unique(sample), sample_name_levels)))
    tables <- lapply(order, function(name) {
      part <- metadata[sample == name, , drop = FALSE]
      data <- summarise_celltype_cellcycle(part, type_order = type_order, phase_order = phase_order)
      data$sample_name <- name
      if ("group" %in% names(part)) {
        groups <- unique(as.character(part$group))
        if (length(groups) != 1L) stop("Sample belongs to multiple groups: ", name)
        data$group <- groups
      }
      data[c("sample_name", intersect("group", names(data)), setdiff(names(data), c("sample_name", "group")))]
    })
    return(do.call(rbind, tables))
  }
  types <- as.character(metadata$cell_type); phases <- as.character(metadata$Phase)
  types[is.na(types) | !nzchar(types)] <- "Unannotated"
  phases[is.na(phases) | !nzchar(phases)] <- "Unassigned"
  types <- factor(types, levels = c(intersect(type_order, unique(types)), sort(setdiff(unique(types), type_order))))
  phases <- factor(phases, levels = c(phase_order, sort(setdiff(unique(phases), phase_order))))
  counts <- table(cell_type = types, Phase = phases)
  data <- as.data.frame(counts, stringsAsFactors = FALSE)
  names(data)[3] <- "cells"
  data$celltype_cells <- as.numeric(rowSums(counts)[as.character(data$cell_type)])
  data$phase_cells <- as.numeric(colSums(counts)[as.character(data$Phase)])
  data$percent_within_celltype <- 100 * data$cells / data$celltype_cells
  data$percent_within_phase <- ifelse(data$phase_cells > 0, 100 * data$cells / data$phase_cells, NA_real_)
  data
}
