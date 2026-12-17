#' Set and get global options for INLA
#' 
#' Set and get global options for INLA
#' 
#' 
#' @aliases inla.option inla.options inla.setOption inla.getOption
#' @param ... Option and value, like `option=value` or `option,
#' value`; see the Examples
#' @param option The option to get. If `option = NULL` then
#' `inla.getOption` will return a named list of
#' current values, otherwise, `option` must be one (or a vector of several) of
#' \describe{
#' \item{inla.call}{The path to the inla-program.}
#' 
#' \item{inla.arg}{Additional arguments to `inla.call`}
#' 
#' \item{num.threads}{Character string with the number of threads to use as
#' `A:B:C`, see `?inla`}
#' 
#' \item{blas.num.threads}{If set to integer '> 0', then this fix the number of threads for blas
#' functions. If set to 0, the the number of threads will be determined adapatively. This value
#' is overrided if the value is set in 'control.expert', hence 'blas.num.threads' provides the
#' default value for 'control.expert$blas.num.threads'. }
#' 
#' \item{smtp}{Sparse matrix library to use, one of `band`, `taucs`, `stiles`
#' or `default`}
#' 
#' \item{safe}{Run in safe-mode (ie try to automatically fix convergence errors)
#' (default `TRUE`)}
#' 
#' \item{keep}{Keep temporary files? If so, you likely also want to set `working.directory="."`}
#' 
#' \item{verbose}{Verbose output?}
#' 
#' \item{save.memory}{Save memory at the cost of (minor) accuracy and computing time?}
#' 
#' \item{internal.opt}{Do internal online optimisations or not}
#' 
#' \item{working.directory}{The name of the working directory (default `tempdir()`)}
#' 
#' \item{silent}{Run the inla-program in a silent mode?}
#' 
#' \item{debug}{Run the inla-program in a debug mode?}
#' 
#' \item{cygwin}{The home of the Cygwin installation (default "C:/cygwin") (Remote
#' computing for Windows only) (No longer in use!)}
#' 
#' \item{ssh.auth.sock}{The ssh bind-adress (value of $SSH_AUTH_SOCK int the
#' Cygwin-shell). (Remote computing for Windows only)}
#' 
#' \item{show.warning.graph.file}{Give a warning for using the obsolete argument
#' `graph.file` instead of `graph`}
#' 
#' \item{scale.model.default}{The default value of argument `scale.model` which
#' optionally scale intrinisic models to have generalized unit average variance}
#' 
#' \item{short.summary}{Use a less verbose output for `summary`. Useful for
#' Markdown documents.}
#' 
#' \item{inla.timeout}{The timeout limit, in whole seconds, for calls to the inla
#' binary. Default is 0, meaning no timeout limit.  Set to a positive integer
#' to terminate inla calls if they run to long.  Fractional seconds are rounded
#' up to the nearest integer. This feature is EXPERIMENTAL and might change at
#' a later stage.}
#' 
#' \item{inla.mode}{Which mode to use in INLA? Default is `"compact"`. Other
#' options are `"classic"` and `"twostage"`.}
#' 
#' \item{malloc.lib}{This option is disabled and no longer in use.}
#'
#' \item{fmesher.evolution}{Control use of fmesher methods during the transition
#' to a separate fmesher package. Only supported value is `2L`, for using the
#' full range of `fmesher` package methods. A higher value may be used in the future
#' to force use of newer methods, but this is not currently implemented.
#' Default is `2L`.}
#' 
#' \item{fmesher.evolution.warn}{logical; whether to show warnings about deprecated
#' use of legacy INLA methods with fmesher package replacements. When `TRUE`,
#' shows deprecation messages for many CRS and mesh
#' related methods, pointing to their `fm_*` replacements. Default
#' since July 2025 is `TRUE`.}
#' 
#' \item{fmesher.evolution.verbosity}{logical or character; at what minimum
#' severity to show warnings about deprecated
#' use of legacy INLA methods with fmesher package replacements.
#' When set to "default" (default), "soft", "warn", or "stop", indicates the
#' minimum warning level used when `fmesher.evolution.warn` is `TRUE`.}
#' 
#' \item{INLAjoint.features}{logical Do not use. By purpose left undocumented}
#'
#' \item{numa}{logical Enable NUMA features (Linux only)}
#'
#' \item{disable.values.warning}{logical Disable warning about missing 'values'}
#'
#' \item{plot.engine}{character; the graphics engine used by `plot.inla()` and
#' the other plot methods. `"base"` (default) uses base graphics, and
#' `"ggplot2"` returns `ggplot2` objects (requires the `ggplot2` package).}
#'}
#' @param list.out logical; If `TRUE`, then `inla.getOption` will return a named
#' list of values, even if only one option is requested.  Default is `NULL`,
#' which means that a named list will be returned if more than one option is
#' requested, and a single value will be returned if only one option is
#' requested. Using `list.out = FALSE` will return a plain vector of values,
#' without names, even if more than one option is requested; the data type may
#' depend on which options are requested, and may be unpredictable, so use only
#' if you know what you're doing.
#' @author Havard Rue \email{hrue@@r-inla.org}
#' @examples
#' 
#'  ## set number of threads
#'  inla.setOption("num.threads", "4:1:1")
#'  inla.setOption(num.threads="4:1:2")
#'  ## check it
#'  inla.getOption("num.threads")
#' 
#' @name inla.option
#' @rdname options
NULL

`inla.getOption.default` <- function() {
    ## this function is not exported. it need to be separate, to avoid infinite recursion
    envir <- inla.get.inlaEnv()
    nt <- get0(".detectCores", envir = envir, inherits = FALSE)
    if (is.null(nt)) {
        nt <- max(1, parallel::detectCores(all.tests = TRUE))
        if (is.na(nt)) nt <- 1
        assign(".detectCores", nt, envir = envir)
    }

    ## default number of threads
    if (nt >= 8) {
        numt <- "8:1:2"
    } else if (nt >= 4) {
        numt <- "4:1:2"
    } else if (nt >= 2) {
        numt <- "2:1:1"
    } else {
        numt <- "1:1:1"
    }

    return(
        list(
            .detectCores = nt, 
            inla.arg = NULL,
            num.threads = numt, 
            blas.num.threads = 0, 
            smtp = "default",
            safe = TRUE, 
            keep = FALSE,
            verbose = FALSE,
            save.memory = FALSE,
            internal.opt = TRUE,
            working.directory = tempdir(),
            silent = TRUE,
            debug = FALSE,
            show.warning.graph.file = TRUE,
            scale.model.default = FALSE,
            short.summary = FALSE,
            inla.timeout = 0, 
            inla.mode = "compact",
            malloc.lib = "mi", 
            fmesher.evolution = 2L,
            fmesher.evolution.warn = TRUE,
            fmesher.evolution.verbosity = "default",
            INLAjoint.features = FALSE,
            numa = FALSE,
            disable.values.warning = FALSE,
            plot.engine = "base"
        )
    )
}

`inla.validOptions` <- function() {
    c("inla.call", names(inla.getOption.default()))
} 

# Non-exported function, used internally in place of `match.arg` to match
# one or more INLA options, with a custom warning message for unknown or
# ambiguous options.
# This allows for partial matching of options while providing informative
# feedback to the user, with logic similar to match.arg.
`inla.matchOption` <- function(option, valid.options = NULL, several.ok = FALSE) {
    if ((length(option) > 1L) && !several.ok) {
        stop("Only one option can be selected.")
    }
    if (is.null(valid.options)) {
        valid.options <- inla.validOptions()
    }
    match.opt <- pmatch(option,
                        valid.options,
                        nomatch = NA_integer_,
                        duplicates.ok = FALSE)
    if (anyNA(match.opt)) {
        warning(
            paste0("Unknown or ambiguous INLA option '",
                   option[is.na(match.opt)],
                   "' will be ignored.",
                   " Valid options are: ",
                   paste0(valid.options, collapse = ", ")),
            immediate. = TRUE)
    }
    # Return the matched options, expanding any partial matches,
    # and removing any that were not matched
    valid.options[match.opt[!is.na(match.opt)]]
}

#' @rdname options
#' @export
`inla.getOption` <- function(option = NULL, list.out = NULL) {
    ## we get 'inla.call' separately to avoid infinite recursion
    default.opt <- inla.getOption.default()
    ## There is no default binary any more. The package used to ship one and
    ## this line called inla.call.builtin() to find it; those builds moved to
    ## inst/obsolete/, so the only binary is the one inla.stiles.install() (or
    ## the user) writes into inla.call, which the loop below reads from `opt`.
    ##
    ## Deliberately NOT inla.binary.path() here: that function calls
    ## inla.getOption("inla.call"), so calling it from inside inla.getOption()
    ## is the infinite recursion the note above warns about. A literal NULL is
    ## also cheaper, this runs on every option read.
    ##
    ## Assigned through [ ] and list(): "default.opt$inla.call <- NULL" would
    ## DROP the element, and "inla.call" would then be an unknown option.
    default.opt["inla.call"] <- list(NULL)
    valid.opt <- names(default.opt)

    ## with no argument, return a named list of current values
    if (missing(option) || is.null(option)) {
        option <- valid.opt
    }
    if (is.null(list.out)) {
        list.out <- length(option) > 1L
    }

    option <- inla.matchOption(option, valid.opt, several.ok = TRUE)
    envir <- inla.get.inlaEnv()
    if (exists("inla.options", envir = envir)) {
        opt <- get("inla.options", envir = envir, inherits = FALSE)
    } else {
        opt <- list()
    }

    ## (A block here used to resolve `inla.call` into a local variable that was
    ## never read again: the value returned for "inla.call" comes from
    ## opt/default.opt in the loop below. Removed with inla.call.builtin(),
    ## since its only remaining effect was to raise when no binary was
    ## installed and so take every other option down with it.)

    res <- list()
    for (i in seq_along(option)) {
        if (inla.is.element(option[i], opt)) {
            val <- list(inla.get.element(option[i], opt))
        } else {
            val <- list(inla.get.element(option[i], default.opt))
        }
        res[i] <- val
        names(res)[i] <- option[i]
    }

    if (!list.out) {
        names(res) <- NULL
        res <- unlist(res)
    }

    return(res)
}

#' @rdname options
#' @export
`inla.setOption` <- function(...) {
    ## supports formats:
    ## inla.setOption("keep", TRUE)
    ## and
    ## inla.setOption(keep=TRUE)
    ## and
    ## inla.setOption(keep=TRUE, num.threads="10:1")

    valid.opt <- inla.validOptions()

    `inla.setOption.core` <- function(option, value) {
        envir <- inla.get.inlaEnv()
        option <- inla.matchOption(option, valid.opt, several.ok = FALSE)
        if (length(option) == 0L) {
            return(invisible())
        }
        if (!exists("inla.options", envir = envir)) {
            assign("inla.options", list(), envir = envir)
        }
        ## Assign into the list directly. This used to build R SOURCE CODE by
        ## pasting the value into a string and parse()ing it, which breaks on
        ## any value that is not valid R source once quoted. A Windows path is
        ## exactly that: shQuote() on Windows yields "C:\Users\...", and the
        ## \U is an invalid escape, so parse() failed with
        ##     '\U' used without hex digits in character string
        ## before anything was assigned. That made inla.setOption(inla.call =
        ## <path>) impossible on Windows, and so inla.stiles.install() could
        ## not finish even after downloading and verifying the binary.
        ## Direct assignment needs no quoting and no parser.
        opt <- get("inla.options", envir = envir, inherits = FALSE)
        if (is.null(value)) {
            ## "inla.options$x = NULL" removed the element; keep that meaning.
            opt[[option]] <- NULL
        } else {
            opt[[option]] <- value
        }
        assign("inla.options", opt, envir = envir)
        return(invisible())
    }

    called <- list(...)
    len <- length(names(called))
    if (len > 0L) {
        for (i in 1L:len) {
            do.call(inla.setOption.core, args = list(names(called)[i], called[[i]]))
        }
    } else {
        inla.setOption.core(...)
    }

    ## add checks that nothing very wrong is set
    dummy <- match.arg(inla.getOption("inla.mode"),
                       c("compact", "classic", "twostage", "experimental"),
                       several.ok = FALSE)
    if (dummy == "experimental") {
        inla.setOption.core("inla.mode", "compact")
    }

    arg <- inla.getOption("working.directory")
    if (!is.null(arg) && inla.anyMultibyteUTF8Characters(arg)) {
        warning(paste0("*** working.directory=[", arg,
                       "] contains multibyte characters. Normally, this will fail.\n"))
    }

    return(invisible())
}


## useful function
`inla.enabled.INLAjoint.features` <- function() {
    return (as.logical(inla.getOption('INLAjoint.features')))
}
