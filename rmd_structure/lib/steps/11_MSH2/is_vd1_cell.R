is_vd1_cell <- function(cell_type) {
    str_detect(as.character(cell_type), "Vd1")
}
