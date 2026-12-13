# Tidy extractors for the plot methods. Each function turns part of a fitted
# `inla` object into a long data frame that a plot engine can draw. They do
# not depend on any graphics package, so every engine draws the same numbers.

## ----- Marginals -------------------------------------------------------------

inla_tidy_marginals <- function(
  x,
  type = c("fixed", "lincomb", "hyper"),
  prior = FALSE,
  intern = FALSE,
  trim = 0.001,
  len = 1001L
) {
  type <- match.arg(type)
  marginals <- inla_marginals_of(x, type, intern)
  if (length(marginals) == 0L) {
    return(NULL)
  }

  # Base `plot.inla()` draws the prior only for fixed effects and
  # hyperparameters, and so does this extractor.
  prior <- prior && type %in% c("fixed", "hyper")
  all_hyper <- if (prior) inla.all.hyper.postprocess(x$all.hyper) else NULL

  labels <- inla.nameunfix(names(marginals))
  pieces <- vector("list", length(marginals))
  no_prior <- character()
  for (i in seq_along(marginals)) {
    marg <- marginals[[i]]
    if (is.null(marg) || all(is.na(marg))) {
      next
    }
    post <- inla_marginal_xy(marg, trim = trim, len = len)
    piece <- inla_curve_df(labels[i], "posterior", post$x, post$y)
    if (prior) {
      xy <- inla_prior_xy(
        marg,
        type = type,
        name = names(marginals)[i],
        all_hyper = all_hyper,
        range = range(post$x),
        intern = intern,
        len = len
      )
      if (is.null(xy)) {
        no_prior <- c(no_prior, labels[i])
      } else {
        piece <- rbind(piece, inla_curve_df(labels[i], "prior", xy$x, xy$y))
      }
    }
    pieces[[i]] <- piece
  }

  if (length(no_prior) > 0L) {
    warning(
      "No prior density available for: ",
      paste(no_prior, collapse = ", "),
      call. = FALSE
    )
  }

  out <- do.call(rbind, pieces)
  if (is.null(out)) {
    return(NULL)
  }
  out$parameter <- factor(out$parameter, levels = unique(labels))
  out$curve <- factor(out$curve, levels = c("posterior", "prior"))
  rownames(out) <- NULL
  out
}

inla_marginals_of <- function(x, type, intern = FALSE) {
  switch(
    type,
    fixed = x$marginals.fixed,
    hyper = if (intern) x$internal.marginals.hyperpar else x$marginals.hyperpar,
    lincomb = {
      derived <- x$marginals.lincomb.derived
      if (length(derived) > 0L) {
        names(derived) <- paste(names(derived), "(derived)")
      }
      c(derived, x$marginals.lincomb)
    }
  )
}

# Posterior density on a regular grid between the `trim` and `1 - trim`
# quantiles. Trimming keeps a long tail (common for precisions) from squashing
# the plot. With `trim = 0` the grid spans the whole marginal.
inla_marginal_xy <- function(marginal, trim = 0.001, len = 1001L) {
  if (trim > 0) {
    lim <- inla.qmarginal(c(trim, 1 - trim), marginal)
  } else {
    lim <- range(inla.smarginal(marginal)$x)
  }
  x <- seq(lim[1], lim[2], length.out = len)
  list(x = x, y = inla.dmarginal(x, marginal))
}

inla_curve_df <- function(parameter, curve, x, density) {
  data.frame(
    parameter = parameter,
    curve = curve,
    x = x,
    density = density,
    stringsAsFactors = FALSE
  )
}

## ----- Priors ----------------------------------------------------------------

# Prior density of one parameter over `range`, on the scale of its marginal.
# The lookup is the one base `plot.inla()` uses. Returns `NULL` when INLA cannot
# evaluate the prior (for example an `expression:` prior).
inla_prior_xy <- function(
  marginal,
  type,
  name,
  all_hyper,
  range,
  intern = FALSE,
  len = 1001L
) {
  if (type == "fixed") {
    section <- "fixed"
    hyperid <- name
  } else {
    id <- unlist(strsplit(attr(marginal, "hyperid"), "\\|"))
    if (length(id) < 2L) {
      return(NULL)
    }
    section <- tolower(id[2])
    hyperid <- id[1]
  }

  xy <- tryCatch(
    inla.get.prior.xy(
      section = section,
      hyperid = hyperid,
      all.hyper = all_hyper,
      range = range,
      intern = intern,
      len = len
    ),
    error = function(e) NULL
  )
  if (is.null(xy)) {
    return(NULL)
  }
  ok <- is.finite(xy$x) & is.finite(xy$y)
  if (!any(ok)) {
    return(NULL)
  }
  list(x = xy$x[ok], y = xy$y[ok])
}
