fit_publication_size <- function(width, height, orientation = "auto") {
    if (!is.finite(width) || !is.finite(height) || width <= 0 || height <= 0) {
        stop("Figure width and height must be positive finite values.", call. = FALSE)
    }
    orientation <- match.arg(orientation, c("auto", "portrait", "landscape"))
    if (orientation == "auto")
        orientation <- if (width > height)
            "landscape"
        else "portrait"
    bounds <- if (orientation == "landscape")
        c(width = 9.69, height = 6.27)
    else c(width = 6.27, height = 9.69)
    scale <- min(bounds[["width"]]/width, bounds[["height"]]/height)
    c(width = width * scale, height = height * scale)
}
