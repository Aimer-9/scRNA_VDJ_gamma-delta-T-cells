publication_pdf_device <- function() {
    if (isTRUE(capabilities("cairo")))
        grDevices::cairo_pdf
    else grDevices::pdf
}
