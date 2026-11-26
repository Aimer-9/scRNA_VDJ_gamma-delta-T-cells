dense_feature_vector <- function(expression_matrix, feature) {
    values <- as.numeric(as.matrix(expression_matrix[feature, , drop = FALSE]))
    names(values) <- colnames(expression_matrix)
    values
}
