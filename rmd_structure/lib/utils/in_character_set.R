in_character_set <- function(x, table) {
    base::match(as_plain_character(x), as_plain_character(table), nomatch = 0L) > 0L
}
