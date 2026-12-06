#' Print Matrix to file
#'
#' Print a matrix or a list of matrices to file
#' @param  x Matrix, list of matrices, or a posterior sample of matrices (a traits x traits x draws
#' array or an \code{mcmc_sample}). A sample is written like a list of matrices, one block per draw,
#' labelled "1", "2", ...
#' @param  output.file Output file
#' @param  ... Additional parameters
#' @return Prints coma separated matrices, with labels
#' @export
#' @rdname PrintMatrix
#' @author Diogo Melo
#' @examples
#' m.list <- RandomMatrix(10, 4)
#' tmp = file.path(tempdir(), "matrix.csv")
#' PrintMatrix(m.list, output.file = tmp )
#'
#' sample <- array(replicate(3, RandomMatrix(4, 1, 1, 5)), c(4, 4, 3))
#' PrintMatrix(sample, output.file = tmp)
PrintMatrix <- function(x, ...) UseMethod('PrintMatrix')

#' @rdname PrintMatrix
#' @method PrintMatrix default
#' @export
PrintMatrix.default <- function(x, output.file, ...){
    .check_not_fit(x, "x")
    if(.is_sample(x))
        return(PrintMatrix.list(.sample_list(x), output.file, ...))
    write.csv(x, output.file)
}

#' @rdname PrintMatrix
#' @method PrintMatrix list
#' @export
PrintMatrix.list <- function(x, output.file, ...){
    .check_not_fit(x, "x")
    if(is.null(names(x))) names(x) <- seq_along(x)
    sink(output.file, type="output")
    on.exit(sink())
    for (i in seq_along(x)) {
        cat(names(x)[i])
        cat('\n')
        write.table(x[[i]], row.names = FALSE, col.names = FALSE, sep=",")
        cat('\n')
    }
    invisible(NULL)
}
