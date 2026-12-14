## nothing to export


`inla.os.uncached` <- function(type = c("linux", "mac", "mac.arm64", "windows", "else")) {
    if (missing(type)) {
        stop("Type of OS is required.")
    }
    type <- match.arg(type)

    if (type == "windows") {
        return(.Platform$OS.type == "windows")
    } else if (type == "mac.arm64") {
        result <- (file.info("/Library")$isdir && file.info("/Applications")$isdir)
        if (is.na(result)) {
            result <- FALSE
        }
        result <- result && (Sys.info()[["machine"]] == "arm64")
        return(result)
    } else if (type == "mac") {
        result <- (file.info("/Library")$isdir && file.info("/Applications")$isdir)
        if (is.na(result)) {
            result <- FALSE
        }
        if (result) {
            ## check that the version is at least the one use to build the binaries.
            s <- system("sw_vers -productVersion", intern = TRUE)
            vers <- as.integer(strsplit(s, ".", fixed = TRUE)[[1]])
            ver <- vers[1] + vers[2] / 10
            s.req <- 10.15 ## @@@HARDCODED@@@
            if (ver < s.req) {
                warning(paste0("Your version, ",
                               s,
                               ", of MacOS might be to old for R-INLA which is built on MacOS ",
                               as.character(s.req)))
            }
        }
        result <- result && (Sys.info()[["machine"]] != "arm64")
        return(result)
    } else if (type == "linux") {
        return((.Platform$OS.type == "unix") && !inla.os("mac") && !inla.os("mac.arm64"))
    } else if (type == "else") {
        return(TRUE)
    } else {
        stop("This shouldn't happen.")
    }
}

inla.os <- function(type = c("linux", "mac", "mac.arm64", "windows", "else")) {
    if (missing(type)) {
        stop("Type of OS is required.")
    }
    type <- match.arg(type)
    envir <- inla.get.inlaEnv()
    key <- paste0(".os.cache.", type)
    val <- get0(key, envir = envir, inherits = FALSE)
    if (!is.null(val)) {
        return(val)
    }
    val <- inla.os.uncached(type)
    assign(key, val, envir = envir)
    return(val)
}

`inla.os.type` <- function() {
    for (os in c("windows", "mac", "mac.arm64", "linux", "else")) {
        if (inla.os(os)) {
            return(os)
        }
    }
    stop("This shouldn't happen.")
}

## this seems be to a nice way to test 32/64 bits architecture.
`inla.os.32or64bit` <- function() {
    return(ifelse(.Machine$sizeof.pointer == 4, "32", "64"))
}
`inla.os.is.32bit` <- function() {
    return(inla.os.32or64bit() == "32")
}
`inla.os.is.64bit` <- function() {
    return(inla.os.32or64bit() == "64")
}
