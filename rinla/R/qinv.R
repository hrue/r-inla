#' Computes (parts of) the inverse of a SPD sparse matrix
#' 
#' This function is a wrapper to `sTiles_qinv()` with similar arguments
#' 
#' @aliases inla.qinv qinv
#' @param Q A SPD matrix, either as a (dense) matrix or sparseMatrix.
#' @param constr Optional linear constraints; see `?INLA::f` and argument `extraconstr`
#' @param reordering This argument is no longer in use and its value is silently ignored. 
#' @param num.threads Number of threads to use. If in format "A:B" or "A:B:C", then "A*B" is used.
#' @return `inla.qinv` returns a `sparseMatrix` of type `dgTMatrix` with the inverse of `Q`,
#'     where `Q` itself is non-zero.
#' @author Havard Rue \email{hrue@@r-inla.org}
#' @examples
#' 
#'  ## dense matrix example
#'  n = 10
#'  A = matrix(runif(n^2), n, n)
#'  Q = A %*% t(A)
#'  print(mean(abs(as.matrix(inla.qinv(Q)) - solve(Q))))
#' 
#'  ## sparse matrix example
#'  rho = 0.9
#'  Q = toeplitz(c(1+rho^2, -rho,  rep(0, n-3), -rho)) / (1-rho^2)
#'  Q = inla.as.dgTMatrix(Q)
#'  Q.inv = inla.qinv(Q)
#'  marginal.variances = diag(inla.qinv(Q))
#' 
#' @name qinv
#' @rdname qinv
#' @export

`inla.qinv` <- function(Q, constr = NULL, reordering = NULL,
                        num.threads = inla.getOption("num.threads"))
{
    stopifnot(!missing(Q) && (is.matrix(Q) || is(Q, "Matrix")))
    cores <- inla.num.threads.to.cores(num.threads)
    return (sTiles::sTiles_qinv(Q = Q, constr = constr, cores = cores))
}

`inla.qinv.ORIG` <- function(Q, constr, reordering = INLA::inla.reorderings(),
                        num.threads = NULL)
{
    t.dir <- inla.tempdir()
    smtp <- match.arg(inla.getOption("smtp"), c("stiles", "taucs", "band", "default"))
    if (smtp == "stiles") smtp <- "taucs"
    if (is.null(num.threads)) {
        num.threads <- inla.getOption("num.threads")
    }
    cores <- numeric(2)
    cores[1] <- max(1, as.integer(strsplit(inla.parse.num.threads(num.threads), ":")[[1]][1]))
    cores[2] <- max(1, as.integer(strsplit(inla.parse.num.threads(num.threads), ":")[[1]][2]))
    nt <- paste0("-t", prod(cores))
    
    Q <- inla.sparse.check(Q)
    if (is(Q, "dgTMatrix")) {
        qinv.file <- inla.write.fmesher.file(Q, filename = inla.tempfile(tmpdir = t.dir))
    } else if (is.character(Q)) {
        qinv.file <- Q
    } else {
        stop("This chould not happen.")
    }

    constr.file <- inla.tempfile(tmpdir = t.dir)
    if (!missing(constr) && !is.null(constr)) {
        stopifnot(is.list(constr))
        A <- as.matrix(constr$A)
        e <- as.numeric(constr$e)
        stopifnot(ncol(A) == ncol(Q))
        stopifnot(nrow(A) == length(e))
        xx <- matrix(c(nrow(A), c(A), c(e)), ncol = 1)
        inla.write.fmesher.file(xx, filename = constr.file)
    }

    if (is.list(reordering)) {
        ## argument is the output from inla.qreordering()
        reordering <- reordering$name
    }
    reordering <- match.arg(reordering)

    inla.set.environment()
    env <- inla.run.environment.set()
    out.file <- inla.tempfile(tmpdir = t.dir)
    if (inla.os("linux") || inla.os("mac") || inla.os("mac.arm64")) {
        s <- system(paste(
            shQuote(inla.call.no.remote()), "-s -m qinv",
            "-r", reordering, "-S", smtp, nt, 
            qinv.file, constr.file, out.file
        ), intern = TRUE)
    } else if (inla.os("windows")) {
        s <- system(paste(
            shQuote(inla.call.no.remote()), "-s -m qinv",
            "-r", reordering, "-S", smtp, nt, 
            qinv.file, constr.file, out.file
        ), intern = TRUE)
    } else {
        stop("\n\tNot supported architecture.")
    }
    inla.run.environment.unset(env)
    
    Qinv <- inla.read.fmesher.file(out.file)
    unlink(t.dir, recursive = TRUE)

    return(Qinv)
}
