#' Generate samples from a GMRF using the GMRFLib implementation
#' 
#' This function is a wrapper to sTiles_qsample() with similar arguments
#' 
#' @aliases inla.qsample qsample
#' @param n Number of samples. Only used if `sample` is not `NULL`
#' @param Q The precision matrix or a filename containing it.
#' @param b The linear term
#' @param mu The mu term
#' @param sample A matrix of optional samples where each column is a sample. If set, then use
#'     this instead of generating new samples
#' @param constr Optional linear constraints; see `?INLA::f` and argument `extraconstr`
#' @param reordering This option is no longer in use and its value will silently be ignored 
#' @param logdens This argument is no longer in use and always `TRUE`. Its value will silently
#'     be ignored. Compute also the log-density of each sample, and the (constrained) mean.
#' @param num.threads Number of threads to use. If in format "A:B:C" or "A:B", then "A*B" is
#'     used.
#' @param compute.mean This argument is no longer in use and its value will silently be ignored
#' @param seed Seed for RNG, if non-zero, set seed using [set.seed()]. If `seed !=0` then
#'     argument `num.threads` is set to 1. In that case, the results are almost surely
#'     reproducible.
#' @param selection This argument is no longer in use and its value will silently
#'     be ignored
#' @param verbose This argument is no longer in use and its value will
#'     silently be ignored
#' 
#' @return The log-density has form -1/2(x-mu)^T Q (x-mu) + b^T x. If `samples` are not `NULL`,
#'     then `samples` are used instead instead of generating new ones. If `sample` is not given
#'     and `logdens` not requested, then `inla.qsample` returns a list with names `sample`,
#'     `logdens` and the (constrained) `mean` is returned, otherwise a matrix with new samples
#'     in each column is returned.
#' 
#' @author Havard Rue \email{hrue@@r-inla.org}
#' @examples
#' 
#' n <- 23
#' A <- matrix(rnorm(n^2) * rbinom(n^2, size = 1, prob = 1/n), n, n)
#' diag(A) <- rnorm(n)
#' Q <- inla.as.sparse(A %*% t(A))
#' m <- 3
#' B <- matrix(rnorm(n*m), n, m)
#' X.solve <- inla.qsolve(Q, B, method = "solve")
#' X.forward <- inla.qsolve(Q, B, method = "forward")
#' X.backward <- inla.qsolve(Q, B, method = "backward")
#' print(max(abs(Q %*% X.solve - B)))
#'
#' @name qsample
#' @rdname qsample
#' @export

`inla.qsample` <- function(n = 1L,
                           Q,
                           b = NULL,
                           mu = NULL,
                           sample, 
                           constr = NULL,
                           reordering = NULL, 
                           seed = NULL,
                           logdens = !missing(sample), 
                           compute.mean = !missing(sample), 
                           num.threads = inla.getOption("num.threads"), 
                           selection = NULL,
                           verbose = inla.getOption("verbose"))
{
    stopifnot(!missing(Q) && (is.matrix(Q) || is(Q, "Matrix")))

    if (is.null(seed)) seed <- 0
    if (seed == 0) {
        cores <- inla.num.threads.to.cores(num.threads)
    } else {
        cores <- 1
        seed <- abs(seed)
    }

    if (missing(sample)) sample <- NULL
    if (is.null(sample) && !logdens) {
        sample <- NULL
    } else {
        logdens <- TRUE
    }

    r <- sTiles::sTiles_qsample(n = n, Q = Q, b = b, mu = mu, sample = sample,
                                constr = constr, seed = seed, cores = cores)

    if (is.null(sample) && !logdens) {
        return (r$x)
    } else {
        nm <- names(r)
        nm[which(nm == "x")] <- "sample" 
        names(r) <- nm
        return(r)
    }
}

`inla.qsample.ORIG` <- function(
                           n = 1L,
                           Q,
                           b,
                           mu,
                           sample,
                           constr,
                           reordering = INLA::inla.reorderings(),
                           seed = 0L,
                           logdens = !(missing(sample)),
                           compute.mean = !(missing(sample)),
                           num.threads = NULL, 
                           selection = NULL,
                           verbose = inla.getOption("verbose"),
                           .debug = FALSE) 
{
    t.dir <- inla.tempdir()
    smtp <- match.arg(inla.getOption("smtp"), c("stiles", "taucs", "band", "default"))
    if (smtp == "stiles") smtp <- "taucs"
    stopifnot(!missing(Q))
    stopifnot(n >= 1L)

    if (is.null(num.threads)) {
        num.threads <- inla.getOption("num.threads")
    }
    if (seed == 0) {
        num.threads <- inla.parse.num.threads(num.threads)
    }

    if (is.list(reordering)) {
        ## argument is the output from inla.qreordering()
        reordering <- reordering$name
    }
    reordering <- match.arg(reordering)

    Q <- inla.sparse.check(Q)
    if (is(Q, "dgTMatrix")) {
        Q.file <- inla.write.fmesher.file(Q, filename = inla.tempfile(tmpdir = t.dir))
    } else if (is.character(Q)) {
        Q.file <- Q
    } else {
        stop("This should not happen.")
    }

    b.file <- inla.tempfile(tmpdir = t.dir)
    mu.file <- inla.tempfile(tmpdir = t.dir)
    constr.file <- inla.tempfile(tmpdir = t.dir)
    x.file <- inla.tempfile(tmpdir = t.dir)
    sample.file <- inla.tempfile(tmpdir = t.dir)
    rng.file <- inla.tempfile(tmpdir = t.dir)
    cmean.file <- inla.tempfile(tmpdir = t.dir)
    selection.file <- inla.tempfile(tmpdir = t.dir)

    if (!missing(b)) {
        stopifnot(length(b) == nrow(Q))
        b <- matrix(b, nrow(Q), 1)
        inla.write.fmesher.file(b, filename = b.file)
    }

    if (!missing(mu)) {
        stopifnot(length(mu) == nrow(Q))
        mu <- matrix(mu, nrow(Q), 1)
        inla.write.fmesher.file(mu, filename = mu.file)
    }

    if (!missing(constr) && !is.null(constr)) {
        stopifnot(is.list(constr))
        A <- as.matrix(constr$A)
        e <- as.numeric(constr$e)
        stopifnot(ncol(A) == ncol(Q))
        stopifnot(nrow(A) == length(e))
        xx <- matrix(c(nrow(A), c(A), c(e)), ncol = 1)
        inla.write.fmesher.file(xx, filename = constr.file)
    }

    if (!missing(sample) && !is.null(sample)) {
        sample <- as.matrix(sample)
        stopifnot(nrow(sample) == nrow(Q))
        stopifnot(ncol(sample) > 0L)
        inla.write.fmesher.file(sample, filename = sample.file)
        n <- ncol(sample) ## redefine n here
    }

    if (!missing(selection) && !is.null(selection)) {
        if (!missing(sample)) {
            stop("Cannot use 'selection' and 'sample' at the same time")
        }
        selection <- as.matrix(selection, ncol = 1)
        stopifnot(nrow(selection) <= nrow(Q))
        inla.write.fmesher.file(selection - 1, filename = selection.file)
    } else {
        ## make the code easier below
        selection <- seq_len(nrow(Q))
    }

    envir <- inla.get.inlaEnv()
    if (seed < 0L) {
        if (!exists("GMRFLib.rng.state", envir = envir)) {
            seed <- 0L
        } else {
            rng.state <- get("GMRFLib.rng.state", envir = envir)
            fp <- file(rng.file, "wb")
            writeBin(as.raw(rng.state), fp)
            close(fp)
        }
    }

    inla.set.environment()
    env <- inla.run.environment.set()
    if (inla.os("linux") || inla.os("mac") || inla.os("mac.arm64")) {
        if (.debug) {
            print(paste(
                shQuote(inla.call.no.remote()), "-s -m qsample",
                paste0("-t", num.threads), "-r", reordering, "-z", seed, "-S", smtp,
                if (verbose) "-v" else "",
                Q.file, x.file, as.integer(n), rng.file,
                sample.file, b.file, mu.file, constr.file, cmean.file, selection.file
            ))
        }
        s <- system(paste(
            shQuote(inla.call.no.remote()), "-s -m qsample",
            paste0("-t", num.threads), "-r", reordering, "-z", seed, "-S", smtp,
            if (verbose) "-v" else "",
            Q.file, x.file, as.integer(n), rng.file,
            sample.file, b.file, mu.file, constr.file, cmean.file, selection.file
        ), intern = TRUE)
    } else if (inla.os("windows")) {
        s <- system(paste(
            shQuote(inla.call.no.remote()), "-s -m qsample",
            paste0("-t", num.threads), "-r", reordering, "-z", seed, "-S", smtp,
            if (verbose) "-v" else "",
            Q.file, x.file, as.integer(n), rng.file,
            sample.file, b.file, mu.file, constr.file, cmean.file, selection.file
        ), intern = TRUE)
    } else {
        stop("\n\tNot supported architecture.")
    }

    inla.run.environment.unset(env)
    fp <- file(rng.file, "rb")
    siz <- file.info(rng.file)$size
    rng.state <- readBin(fp, raw(), siz)
    close(fp)
    assign("GMRFLib.rng.state", rng.state, envir = envir)

    x <- inla.read.fmesher.file(x.file)
    cmean <- inla.read.fmesher.file(cmean.file)

    nx <- dim(x)[1L] - 1L
    samples <- matrix(x[-(nx + 1L), , drop = FALSE], nx, n)
    colnames(samples) <- paste0("sample:", 1L:n)
    rownames(samples) <- paste0("x:", selection)
    ld <- c(x[nx + 1L, ])
    names(ld) <- paste("logdens", 1L:n, sep = "")

    unlink(t.dir, recursive = TRUE)

    if (logdens || compute.mean) {
        return(list(sample = samples, logdens = ld, mean = cmean))
    } else {
        return(samples)
    }
}
