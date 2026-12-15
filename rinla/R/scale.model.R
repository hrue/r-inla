#' Scale an intrinsic GMRF model
#' 
#' This function scales an intrinsic GMRF model so the geometric mean of the
#' marginal variances is one
#' 
#' 
#' @aliases inla.scale.model scale.model
#' @param Q A SPD matrix, either as a (dense) matrix or `sparseMatrix`
#' @param constr Linear constraints spanning the null-space of `Q`; see
#' `?INLA::f` and argument `extraconstr`
#' @param eps A small constant added to the diagonal of `Q` if
#' `constr`
#' @return `inla.scale.model` returns a `sparseMatrix` of type
#' `dgTMatrix` scaled so the geometric mean of the marginal variances (of
#' the possible non-singular part of `Q`) is one, for each connected
#' component of the matrix.
#' @author Havard Rue \email{hrue@@r-inla.org}
#' @examples
#' 
#'  ## Q is singular
#'  data(Germany)
#'  g = system.file("demodata/germany.graph", package="INLA")
#'  Q = -inla.graph2matrix(g)
#'  diag(Q) = 0
#'  diag(Q) = -rowSums(Q)
#'  n = dim(Q)[1]
#'  Q.scaled = inla.scale.model(Q, constr = list(A = matrix(1, 1, n), e=0))
#'  print(diag(MASS::ginv(as.matrix(Q.scaled))))
#' 
#'  ## Q is singular with 3 connected components
#'  g = inla.read.graph("6 1 2 2 3 2 2 1 3 3 2 1 2 4 1 5 5 1 4 6 0")
#'  print(paste("Number of connected components", g$cc$n))
#'  Q = -inla.graph2matrix(g)
#'  diag(Q) = 0
#'  diag(Q) = -rowSums(Q)
#'  n = dim(Q)[1]
#'  Q.scaled = inla.scale.model(Q, constr = list(A = matrix(1, 1, n), e=0))
#'  print(diag(MASS::ginv(as.matrix(Q.scaled))))
#' 
#'  ## Q is non-singular with 3 connected components. no constraints needed
#'  diag(Q) = diag(Q) + 1
#'  Q.scaled = inla.scale.model(Q)
#'  print(diag(MASS::ginv(as.matrix(Q.scaled))))
#'  
#' @name scale.model
#' @rdname scale.model
#' @export
inla.scale.model <- function(Q, constr = NULL, eps = sqrt(.Machine$double.eps))
{
    res <- inla.scale.model.internal(Q = Q, constr = constr, eps = eps)
    return(res$Q)
}


inla.scale.model.internal <- function(Q, constr = NULL, eps = sqrt(.Machine$double.eps),
                                      max.batch.work = 2e7)
{
    N <- nrow(Q)
    marg.var <- rep(0, N)
    Q <- inla.as.sparse(Q)
    g <- inla.read.graph(Q)
    nodes <- g$cc$nodes
    sizes <- lengths(nodes)
    multi <- which(sizes > 1L)
    single <- unlist(nodes[sizes == 1L], use.names = FALSE)
    marg.var[single] <- 1
    fac.node <- rep(1, N)
    dQ <- diag(Q)
    eeps <- if (is.null(constr)) 0 else eps

    ## constraint rows touching each component (zero rows dropped, as before)
    if (!is.null(constr)) {
        A.all <- as.matrix(constr$A)
        e.all <- as.numeric(constr$e)
    }
    nrow.k <- integer(length(multi))
    if (!is.null(constr)) {
        nrow.k <- vapply(multi, function(k) sum(rowSums(abs(A.all[, nodes[[k]], drop = FALSE])) != 0), 1L)
    }
    ## batches: cumulative (nodes x constraints) work kept below max.batch.work
    batch <- integer(length(multi))
    b <- 1L; n.acc <- 0; c.acc <- 0
    for (m in seq_along(multi)) {
        n.new <- n.acc + sizes[multi[m]]
        c.new <- c.acc + nrow.k[m]
        if (m > 1L && n.new * c.new > max.batch.work) {
            b <- b + 1L; n.new <- sizes[multi[m]]; c.new <- nrow.k[m]
        }
        batch[m] <- b; n.acc <- n.new; c.acc <- c.new
    }

    for (bb in unique(batch)) {
        ks <- multi[batch == bb]
        idx <- unlist(nodes[ks], use.names = FALSE)
        nb <- length(idx)
        pos <- split(seq_len(nb), rep(seq_along(ks), sizes[ks]))
        d.add <- rep(vapply(ks, function(k) max(dQ[nodes[[k]]]), 0.0), sizes[ks]) * eeps
        QQ <- Q[idx, idx, drop = FALSE]
        QQ <- QQ + Diagonal(nb, d.add)
        cconstr <- NULL
        if (!is.null(constr)) {
            rows <- list(); ee <- list()
            for (m in seq_along(ks)) {
                Ak <- A.all[, nodes[[ks[m]]], drop = FALSE]
                keep <- rowSums(abs(Ak)) != 0
                if (any(keep)) {
                    Ab <- matrix(0, sum(keep), nb)
                    Ab[, pos[[m]]] <- Ak[keep, , drop = FALSE]
                    rows[[length(rows) + 1L]] <- Ab
                    ee[[length(ee) + 1L]] <- e.all[keep]
                }
            }
            cconstr <- list(A = do.call(rbind, c(list(matrix(0, 0, nb)), rows)),
                            e = unlist(ee))
            if (is.null(cconstr$e)) cconstr$e <- numeric(0)
        }
        res <- inla.qinv(QQ, constr = cconstr)
        dg <- diag(res)
        for (m in seq_along(ks)) {
            v <- dg[pos[[m]]]
            fac <- exp(mean(log(v)))
            fac.node[nodes[[ks[m]]]] <- fac
            marg.var[nodes[[ks[m]]]] <- v / fac
        }
    }

    ## scale each component block; set singletons' diagonal to 1
    Q@x <- Q@x * fac.node[Q@i + 1L]
    if (length(single)) {
        is.s <- logical(N); is.s[single] <- TRUE
        on.diag <- (Q@i == Q@j) & is.s[Q@i + 1L]
        Q@x[on.diag] <- 1
        miss <- setdiff(single, Q@i[on.diag] + 1L)
        if (length(miss)) {
            Q@i <- c(Q@i, as.integer(miss - 1L))
            Q@j <- c(Q@j, as.integer(miss - 1L))
            Q@x <- c(Q@x, rep(1, length(miss)))
        }
    }
    return(list(Q = Q, var = marg.var))
}


inla.scale.model.internal.ORIG <- function(Q, constr = NULL, eps = sqrt(.Machine$double.eps))
{
    ## return also the scaled marginal variances

    marg.var <- rep(0, nrow(Q))
    Q <- inla.as.sparse(Q)
    g <- inla.read.graph(Q)
    for (k in seq_len(g$cc$n)) {
        i <- g$cc$nodes[[k]]
        n <- length(i)
        QQ <- Q[i, i, drop = FALSE]
        if (n == 1) {
            QQ[1, 1] <- 1
            marg.var[i] <- 1
        } else {
            cconstr <- constr
            if (!is.null(constr)) {
                ## GMRFLib will not automatically drop duplicated constraints anymore... Let's
                ## see if this issue comes up
                cconstr$A <- constr$A[, i, drop = FALSE]
                eeps <- eps
                idx.zero <- which(rowSums(abs(cconstr$A)) == 0)
                if (length(idx.zero) > 0) {
                    cconstr$A <- cconstr$A[-idx.zero,, drop = FALSE]
                    cconstr$e <- cconstr$e[-idx.zero]
                }
            } else {
                eeps <- 0
            }
            res <- inla.qinv(QQ + Diagonal(n) * max(diag(QQ)) * eeps, constr = cconstr)
            fac <- exp(mean(log(diag(res))))
            QQ <- fac * QQ
            marg.var[i] <- diag(res) / fac
        }
        Q[i, i] <- QQ
    }
    return(list(Q = Q, var = marg.var))
}

