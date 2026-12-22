#' Compute matrix reorderings using internal algorithms
#' 
#' This function is a wrapper for `sTiles_qreordering()` with similar arguments. This function
#' is ment to be used for illustration purposes only
#' 
#' @aliases inla.qreordering qreordering
#' @param graph An `(inla-)graph` object
#' @param reordering The reordering algorithm to be used; see `?sTiles_qreordering`
#' @return `inla.qreordering` returns a list with the name of the reordering algorithm used or
#'     found, the reordering code for the reordering algorithm, the reordering and its
#'     inverse.
#' @author Havard Rue \email{hrue@@r-inla.org}
#' @examples
#' 
#'  g <- system.file("demodata/germany.graph", package="INLA")
#'  r <- inla.qreordering(g)
#'  m <- inla.graph2matrix(g)
#'  r <- inla.qreordering(m)
#' 
#' @name qreordering
#' @rdname qreordering
#' @export 

`inla.qreordering` <- function(graph = NULL, reordering = NULL)
{
    num.threads = inla.getOption("num.threads")
    cores <- inla.num.threads.to.cores(num.threads)
    if (is.null(reordering)) reordering <- 9L
    
    if (inla.is.matrix(graph)) {
        Q <- inla.as.sparse(graph)
    } else if (inla.is.fmesher.file(graph)) {
        Q <- inla.as.sparse(inla.graph2matrix(inla.read.fmesher.file(graph)))
    } else {
        Q <- inla.graph2matrix(inla.read.graph(graph))
    }
    
    return (sTiles::sTiles_qreordering(Q, ordering = reordering, cores = cores))
}


`inla.qreordering.ORIG` <- function(graph, reordering = inla.reorderings())
{
    reordering <- match.arg(reordering)

    if (inla.is.matrix(graph)) {
        graph <- inla.sparse.check(graph)
        g.file <- inla.write.fmesher.file(graph)
        g.remove <- TRUE
    } else if (inla.is.fmesher.file(graph)) {
        g.file <- graph
        g.remove <- FALSE
    } else {
        g <- inla.read.graph(graph)
        g.file <- inla.write.graph(g, filename = tempfile())
        g.remove <- TRUE
    }

    ## smtp must be taucs
    if (inla.os("linux") || inla.os("mac") || inla.os("mac.arm64")) {
        s <- system(paste(
            shQuote(inla.call.no.remote()), "-s -m qreordering",
            "-r", reordering, "-S", "taucs", g.file
        ), intern = TRUE)
    } else if (inla.os("windows")) {
        s <- system(paste(
            shQuote(inla.call.no.remote()), "-s -m qreordering",
            "-r", reordering, "-S", "taucs", g.file
        ), intern = TRUE)
    } else {
        stop("\n\tNot supported architecture.")
    }

    if (g.remove) {
        unlink(g.file)
    }

    for (i in seq_along(s)) {
        ## the output contains this code, as there may be some other output before this
        if (as.character(s[i]) == "QREORDERING") {
            break
        }
    }
    s <- s[-(1:i)]

    nm <- as.character(s[1L])
    code <- as.numeric(s[2L])
    s <- as.numeric(s[-c(1L, 2L)])
    r <- s + 1L
    ir <- r
    ir[r] <- seq_along(r)

    return(list(name = nm, code = code, reordering = r, ireordering = ir))
}
