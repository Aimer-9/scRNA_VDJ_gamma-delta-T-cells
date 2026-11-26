safe_cor <- function(x, y) {
    if (length(x) < 3L || stats::sd(x) == 0 || stats::sd(y) == 0) {
        return(NA_real_)
    }
    suppressWarnings(stats::cor(x, y, method = "spearman", use = "complete.obs"))
}
