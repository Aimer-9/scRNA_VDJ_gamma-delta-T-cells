allocate_cells <- function(group_sizes, target_cells, min_cells_per_group) {
  sizes <- as.integer(group_sizes)
  names(sizes) <- names(group_sizes)

  if (target_cells >= sum(sizes)) {
    return(sizes)
  }

  allocation <- pmin(sizes, min_cells_per_group)
  if (sum(allocation) > target_cells) {
    raw_allocation <- target_cells * sizes / sum(sizes)
    allocation <- pmax(1L, floor(raw_allocation))
    while (sum(allocation) > target_cells) {
      candidates <- names(allocation)[allocation > 1L]
      remove_from <- candidates[which.min(raw_allocation[candidates] - floor(raw_allocation[candidates]))]
      allocation[remove_from] <- allocation[remove_from] - 1L
    }
    while (sum(allocation) < target_cells) {
      capacity <- sizes - allocation
      add_to <- names(capacity)[which.max(capacity)]
      if (capacity[[add_to]] <= 0L) {
        break
      }
      allocation[add_to] <- allocation[add_to] + 1L
    }
    return(allocation)
  }

  remaining <- target_cells - sum(allocation)
  capacity <- sizes - allocation
  while (remaining > 0 && any(capacity > 0)) {
    raw_extra <- remaining * capacity / sum(capacity)
    extra <- pmin(capacity, floor(raw_extra))
    if (sum(extra) == 0L) {
      add_to <- names(capacity)[which.max(capacity)]
      extra[add_to] <- 1L
    }
    allocation <- allocation + extra
    remaining <- target_cells - sum(allocation)
    capacity <- sizes - allocation
  }

  allocation
}
