## Nothing to Export

### Binary I/O and interpretation of vectors

`inla.interpret.vector` <- function(xx, debug = FALSE)
{
    if (is.null(xx)) {
        return(NULL)
    }
    len <- length(xx)
    np <- as.integer(xx[2L])
    np2 <- 2L * np + 2L
    stopifnot((len %% np2) == 0L)
    m <- len %/% np2
    dim(xx) <- c(np2, m)
    ## rows 3:np2 of the record matrix are (p1, q1, p2, q2, ...). Transposing
    ## the np x 2 blocks gives the np x (2m) layout of the original.
    res <- xx[-(1:2), , drop = FALSE]
    dim(res) <- c(2L, np, m)
    res <- aperm(res, c(2L, 1L, 3L))
    dim(res) <- c(np, 2L * m)
    return(res)
}

`inla.interpret.vector.ORIG` <- function(xx, debug = FALSE)
{
    if (is.null(xx)) {
        return(NULL)
    }

    if (debug) {
        cat("\tEnter inla.interpret.vector ... length(xx) = ", length(xx), "\n")
    }

    len <- length(xx)
    np <- as.integer(xx[2L])
    stopifnot((len %% (2L * np + 2L)) == 0L)
    res.ncol <- (2L * len) %/% (2L * np + 2L)
    res.ncol2 <- res.ncol %/% 2L
    m <- 1L
    ii <- 3L
    np2 <- 2L * np + 2L
    res <- matrix(NA, np, res.ncol)

    idx <- seq.int(from = 3L, by = np2, length.out = res.ncol2)
    idx2 <- seq.int(1L, by = 2L, length.out = res.ncol2)
    for(i in 1L:np) {
        idx3 <- idx + 2L * (i-1L)
        res[i, idx2] <- xx[idx3]
        res[i, idx2 + 1L] <- xx[idx3 + 1L]
    }

    if (debug) {
        cat("\tLeave inla.interpret.vector ...\n")
    }

    return(res)
}

`inla.interpret.vector.list` <- function(xx, colnames = NULL)
{
    if (is.null(xx)) {
        return(NULL)
    }
    len <- length(xx)
    np <- as.integer(xx[2L])
    np2 <- 2L * np + 2L
    regular <- FALSE
    if (!is.na(np) && np >= 1L && len >= np2 && len %% np2 == 0L) {
        m <- len %/% np2
        regular <- all(xx[seq.int(2L, by = np2, length.out = m)] == np)
    }
    dn <- if (is.null(colnames)) NULL else list(NULL, colnames)
    if (regular) {
        ## every marginal has np points: one shared attribute list
        at <- list(dim = c(np, 2L), dimnames = dn)
        base <- c(seq.int(3L, np2, by = 2L), seq.int(4L, np2, by = 2L))
        res <- lapply(seq.int(0L, by = np2, length.out = m),
                      function(off) `attributes<-`(xx[base + off], at))
    } else {
        ## variable number of points: scan offsets, then gather
        nps <- integer(len %/% 4L)
        inds <- integer(len %/% 4L)
        count <- 0L
        ind <- 2L
        while (ind < len) {
            count <- count + 1L
            np <- as.integer(xx[ind])
            inds[count] <- ind + 1L
            nps[count] <- np
            ind <- ind + 2L * np + 2L
        }
        res <- .mapply(function(s, k) {
            ii <- seq.int(s, by = 2L, length.out = k)
            `attributes<-`(xx[c(ii, ii + 1L)], list(dim = c(k, 2L), dimnames = dn))
        }, list(inds[seq_len(count)], nps[seq_len(count)]), NULL)
    }
    return(res)
}

`inla.interpret.vector.list.ORIG` <- function(xx)
{
    if (is.null(xx)) {
        return(NULL)
    }

    ## this gives approximately the correct length, most likely, an
    ## upper bound.
    m.approx <- length(xx) %/% 54L
    nps <- integer(m.approx) ## all lengths
    inds <- integer(m.approx) ## all offsets where the density starts

    ## need to get the lengths and the offsets as they vary.
    count <- 0L
    ind <- 2L
    while (ind < length(xx)) {
        count <- count + 1L
        np <- as.integer(xx[ind])
        inds[count] <- ind + 1L
        nps[count] <- np
        ind <- ind + 2L * np + 2L
    }

    fun <- function(m, xx, inds, nps) {
        ii <- seq.int(inds[m], length.out = nps[m], by = 2L)
        return(cbind(xx[ii], xx[ii + 1L]))
    }
    res <- lapply(1L:count, fun, xx, inds, nps)
    return(res)
}

`inla.read.binary.file` <- function(file, silent = TRUE)
{
    if (file.exists(file)) {
        fp <- file(file, "rb")
        ## compute len in number of doubles
        siz.numeric <- 8L
        siz <- file.info(file)$size
        len <- siz %/% siz.numeric
        ## file should consists of only double's
        stopifnot(len * siz.numeric == siz)
        xx <- readBin(fp, numeric(), n = len)
        if (anyNA(xx)) {
            ## true for NaN as well
            xx[is.nan(xx)] <- NA
        }
        close(fp)
    } else {
        if (!silent) {
            warning(paste("File does not exits: ", file))
        }
        xx <- NULL
    }

    return(xx)
}
