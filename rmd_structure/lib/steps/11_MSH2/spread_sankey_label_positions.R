spread_sankey_label_positions <- function(label_y, total, min_gap = NULL, pad = NULL) {
    if (length(label_y) <= 1 || total <= 0) {
        return(label_y)
    }
    if (is.null(min_gap)) {
        min_gap <- max(total * 0.045, 0.8)
    }
    if (is.null(pad)) {
        pad <- min(total * 0.04, 1)
    }
    lower <- pad
    upper <- total - pad
    if ((length(label_y) - 1) * min_gap > (upper - lower)) {
        return(seq(from = upper, to = lower, length.out = length(label_y))[rank(-label_y, ties.method = "first")])
    }
    ord <- order(label_y)
    y <- label_y[ord]
    for (i in seq_along(y)[-1]) {
        y[i] <- max(y[i], y[i - 1] + min_gap)
    }
    overflow <- max(y) - upper
    if (overflow > 0) {
        y <- y - overflow
    }
    for (i in rev(seq_along(y)[-length(y)])) {
        y[i] <- min(y[i], y[i + 1] - min_gap)
    }
    underflow <- lower - min(y)
    if (underflow > 0) {
        y <- y + underflow
    }
    out <- numeric(length(label_y))
    out[ord] <- y
    out
}
