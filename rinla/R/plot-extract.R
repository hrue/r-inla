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

## ----- Random effects --------------------------------------------------------

# Posterior summaries of one random-effect term, one row for each element, with
# its replicate, group and part. Rows of `summary.random` run replicate by
# replicate, then group by group, then part by part (models such as `bym` have
# two parts).
inla_tidy_random <- function(x, term) {
  i <- match(term, names(x$summary.random))
  if (is.na(i)) {
    stop("No random effect called '", term, "'.", call. = FALSE)
  }
  rr <- x$summary.random[[i]]
  size <- x$size.random[[i]]
  n_rep <- size$nrep
  n_group <- size$ngroup
  n_orig <- size$n %/% n_group
  big_n_orig <- size$N %/% n_group
  n_part <- if (size$N > size$n) size$N %/% size$n else 1L
  q <- inla_quantile_cols(rr)

  cells <- expand.grid(
    part = seq_len(n_part),
    group = seq_len(n_group),
    replicate = seq_len(n_rep)
  )
  pieces <- vector("list", nrow(cells))
  for (k in seq_len(nrow(cells))) {
    cell <- cells[k, ]
    idx <- (cell$replicate - 1) *
      size$N +
      (cell$group - 1) * big_n_orig +
      (cell$part - 1) * n_orig +
      seq_len(n_orig)
    pieces[[k]] <- data.frame(
      term = term,
      ID = rr$ID[idx],
      replicate = cell$replicate,
      group = cell$group,
      part = cell$part,
      mean = rr$mean[idx],
      lower = if (is.null(q)) NA_real_ else rr[[q[["lower"]]]][idx],
      upper = if (is.null(q)) NA_real_ else rr[[q[["upper"]]]][idx],
      stringsAsFactors = FALSE
    )
  }
  out <- do.call(rbind, pieces)
  rownames(out) <- NULL
  attr(out, "level") <- attr(q, "level")
  out
}

# Names of the outermost quantile columns of a summary table, with their
# probabilities as the attribute "level". `NULL` if there are fewer than two.
inla_quantile_cols <- function(df) {
  cols <- grep("quant$", names(df), value = TRUE)
  if (length(cols) < 2L) {
    return(NULL)
  }
  p <- as.numeric(sub("quant$", "", cols))
  out <- c(lower = cols[which.min(p)], upper = cols[which.max(p)])
  attr(out, "level") <- range(p)
  out
}

## ----- Linear predictor ------------------------------------------------------

# Posterior summaries of the linear predictor and the fitted values against
# their index. With an `A` matrix the predictor has two blocks, `A` times the
# predictor and the original predictor, as in base `plot.inla()`.
inla_tidy_predictor <- function(x) {
  n <- x$size.linear.predictor$n
  if (is.null(n)) {
    return(NULL)
  }
  tables <- list(
    "Linear predictor" = x$summary.linear.predictor,
    "Fitted values" = x$summary.fitted.values
  )
  tables <- tables[!vapply(tables, is.null, logical(1))]
  if (length(tables) == 0L) {
    return(NULL)
  }

  n_total <- nrow(tables[[1L]])
  if (identical(as.integer(x$size.linear.predictor$nrep), 2L)) {
    n_a <- n_total - n
    blocks <- list(
      "A x predictor" = seq_len(n_a),
      "Original predictor" = n_a + seq_len(n)
    )
  } else {
    blocks <- list("All" = seq_len(n))
  }

  pieces <- list()
  for (scale in names(tables)) {
    tab <- tables[[scale]]
    q <- inla_quantile_cols(tab)
    for (block in names(blocks)) {
      idx <- blocks[[block]]
      pieces[[length(pieces) + 1L]] <- data.frame(
        scale = scale,
        block = block,
        index = seq_along(idx),
        mean = tab$mean[idx],
        lower = if (is.null(q)) NA_real_ else tab[[q[["lower"]]]][idx],
        upper = if (is.null(q)) NA_real_ else tab[[q[["upper"]]]][idx],
        stringsAsFactors = FALSE
      )
    }
  }
  out <- do.call(rbind, pieces)
  out$scale <- factor(out$scale, levels = names(tables))
  out$block <- factor(out$block, levels = names(blocks))
  rownames(out) <- NULL
  out
}

## ----- Intervals -------------------------------------------------------------

# Posterior means and outermost quantiles of the fixed effects and the linear
# combinations, one row for each parameter. Hyperparameters are left out: they
# sit on unrelated scales, so one interval plot does not compare them.
inla_tidy_intervals <- function(x) {
  tables <- list(
    "Fixed effects" = x$summary.fixed,
    "Linear combinations" = rbind(
      inla_rename_rows(x$summary.lincomb.derived, "(derived)"),
      x$summary.lincomb
    )
  )
  tables <- tables[vapply(tables, NROW, integer(1)) > 0L]
  if (length(tables) == 0L) {
    return(NULL)
  }

  pieces <- list()
  for (type in names(tables)) {
    tab <- tables[[type]]
    q <- inla_quantile_cols(tab)
    pieces[[type]] <- data.frame(
      type = type,
      parameter = inla.nameunfix(rownames(tab)),
      mean = tab$mean,
      lower = if (is.null(q)) NA_real_ else tab[[q[["lower"]]]],
      upper = if (is.null(q)) NA_real_ else tab[[q[["upper"]]]],
      stringsAsFactors = FALSE
    )
    level <- attr(q, "level")
  }
  out <- do.call(rbind, pieces)
  out$type <- factor(out$type, levels = names(tables))
  out$parameter <- factor(out$parameter, levels = rev(unique(out$parameter)))
  rownames(out) <- NULL
  attr(out, "level") <- level
  out
}

inla_rename_rows <- function(tab, suffix) {
  if (NROW(tab) > 0L) {
    rownames(tab) <- paste(rownames(tab), suffix)
  }
  tab
}

## ----- CPO and PIT -----------------------------------------------------------

# CPO and PIT values, one row for each observation with both, labelled by
# likelihood. For a discrete likelihood the PIT is modified to
# Prob(y < y_obs) + 0.5 Prob(y = y_obs), which is `pit - 0.5 * cpo`, as in
# base `plot.inla()`.
inla_tidy_cpo <- function(x) {
  cpo <- x$cpo
  if (is.null(cpo) || length(cpo$cpo) == 0L || length(cpo$pit) == 0L) {
    return(NULL)
  }
  n <- length(cpo$cpo)
  family_id <- x$misc$family
  if (length(family_id) != n) {
    family_id <- rep(1L, n)
  }
  family_names <- x$.args$family
  family <- paste0(family_names[family_id], "[", family_id, "]")
  discrete <- vapply(
    family_names,
    function(f) {
      isTRUE(inla.model.properties(f, section = "likelihood")$discrete)
    },
    logical(1)
  )[family_id]

  out <- data.frame(
    index = seq_len(n),
    family = factor(family, levels = unique(family[order(family_id)])),
    discrete = unname(discrete),
    cpo = cpo$cpo,
    pit = ifelse(discrete, cpo$pit - 0.5 * cpo$cpo, cpo$pit),
    failure = cpo$failure > 0,
    stringsAsFactors = FALSE
  )
  ok <- !is.na(out$cpo) & !is.na(out$pit) & !is.na(out$failure)
  out <- out[ok, ]
  rownames(out) <- NULL
  out
}

## ----- Optimiser trace -------------------------------------------------------

# The objective and each hyperparameter at every iteration of the mode search,
# in long form. The objective is shown as log10(f - min(f) + 1), the scale base
# `plot.inla()` uses.
inla_tidy_opt_trace <- function(x) {
  trace <- x$misc$opt.trace
  if (is.null(trace) || length(trace$f) == 0L) {
    return(NULL)
  }
  theta <- as.matrix(trace$theta)
  theta_names <- names(x$mode$theta)
  if (length(theta_names) != ncol(theta)) {
    theta_names <- paste0("theta", seq_len(ncol(theta)))
  }
  objective <- "log10(f - min(f) + 1)"
  series <- c(objective, theta_names)
  out <- data.frame(
    series = rep(series, each = length(trace$f)),
    nfunc = rep(as.numeric(trace$nfunc), times = length(series)),
    value = c(log10(trace$f - min(trace$f) + 1), as.vector(theta)),
    stringsAsFactors = FALSE
  )
  out$series <- factor(out$series, levels = series)
  out
}

## ----- Kolmogorov-Smirnov ----------------------------------------------------

# The curves of `inla.ks.plot()`: the scaled deviation (Fn - F) sqrt(n) of the
# empirical distribution from `cdf`, with +/- 2 standard deviations under the
# null hypothesis. The K-S statistic and test are attributes.
inla_tidy_ks <- function(x, cdf, ...) {
  x <- x[!is.na(x)]
  test <- stats::ks.test(x, cdf, ...)
  n <- length(x)
  fn <- (seq_len(n) - 0.5) / n
  f <- cdf(sort(x))
  out <- data.frame(
    f = f,
    fn = fn,
    deviation = (fn - f) * sqrt(n),
    band = 2 * sqrt(fn * (1 - fn))
  )
  attr(out, "statistic") <- max(abs(out$deviation))
  attr(out, "n") <- n
  attr(out, "test") <- test
  out
}

## ----- Sparsity patterns -----------------------------------------------------

# The non-zero pattern of the precision matrix, the reordered precision matrix
# and its Cholesky factor, from the images that `control.compute = list(q =
# TRUE)` stores. The images are at most 512 x 512, so a cell can stand for a
# block of the matrix. `value` is the share of non-zero entries in the cell.
inla_tidy_precision <- function(x) {
  images <- list(
    "Precision matrix" = x$Q$Q,
    "Reordered precision matrix" = x$Q$Q.reorder,
    "Cholesky factor" = x$Q$L
  )
  images <- images[!vapply(images, is.null, logical(1))]
  if (length(images) == 0L) {
    return(NULL)
  }
  pieces <- lapply(names(images), function(panel) {
    grey <- attr(images[[panel]], "grey")
    nz <- which(grey < 1, arr.ind = TRUE)
    data.frame(
      panel = panel,
      row = nz[, 1L],
      col = nz[, 2L],
      value = 1 - grey[nz],
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, pieces)
  out$panel <- factor(out$panel, levels = names(images))
  out
}

# The non-zero pattern of a graph or sparse matrix, as `inla.spy()` draws it.
inla_tidy_spy <- function(graph, ..., reordering = NULL) {
  m <- try(inla.as.sparse(graph), silent = TRUE)
  if (inherits(m, "try-error")) {
    m <- inla.graph2matrix(graph, ...)
  }
  if (!is.null(reordering)) {
    r <- if ("reordering" %in% names(reordering)) {
      reordering$reordering
    } else {
      reordering
    }
    m@i <- as.integer(r[1L + m@i]) - 1L
    m@j <- as.integer(r[1L + m@j]) - 1L
  }
  data.frame(row = m@i + 1L, col = m@j + 1L, value = 1)
}

## ----- Survival data ---------------------------------------------------------

# Segments and event markers of an `inla.surv` object, one segment for each
# observation (or each subject, for data with a `subject`), as
# `plot.inla.surv()` draws them.
inla_tidy_surv <- function(object) {
  if (is.null(object$subject)) {
    inla_tidy_surv_intervals(object)
  } else {
    inla_tidy_surv_subjects(object)
  }
}

inla_tidy_surv_intervals <- function(object) {
  n <- length(object$time)
  truncation <- object$truncation
  if (is.null(truncation)) {
    truncation <- rep(0, n)
  }
  event <- object$event
  start <- ifelse(event %in% c(3, 4), object$lower, truncation)
  end <- ifelse(
    event == 1,
    object$time,
    ifelse(event == 0, object$lower, object$upper)
  )
  labels <- c(
    "0" = "right censored",
    "1" = "event",
    "2" = "left censored",
    "3" = "interval censored",
    "4" = "event in interval"
  )
  type <- factor(labels[as.character(event)], levels = labels)
  segments <- data.frame(id = seq_len(n), start = start, end = end, type = type)

  marker_x <- ifelse(
    event %in% c(1, 4),
    object$time,
    ifelse(event == 0, object$lower, object$upper)
  )
  markers <- data.frame(id = seq_len(n), x = marker_x, type = type)
  # Interval censoring marks both ends
  ic <- which(event == 3)
  if (length(ic) > 0L) {
    markers <- rbind(
      markers,
      data.frame(id = ic, x = object$lower[ic], type = type[ic])
    )
  }
  list(segments = segments, markers = markers)
}

# `inla.surv()` stores the time of a non-detection in `lower` and 0 in `time`.
inla_tidy_surv_subjects <- function(object) {
  subject <- object$subject
  time <- ifelse(object$event == 0, object$lower, object$time)
  ids <- sort(unique(subject))
  segments <- data.frame(
    id = ids,
    start = vapply(ids, function(i) min(time[subject == i]), numeric(1)),
    end = vapply(ids, function(i) max(time[subject == i]), numeric(1))
  )
  type <- factor(
    ifelse(object$event == 1, "detected", "not detected"),
    levels = c("detected", "not detected")
  )
  markers <- data.frame(id = subject, x = time, type = type)
  list(segments = segments, markers = markers)
}

## ----- Observed and fitted ---------------------------------------------------

# Observed responses against their fitted values. The response is the left-hand
# side of the formula, evaluated in the data of the fit. The observations are
# the first `length(y)` rows of `summary.fitted.values`, with or without an `A`
# matrix. Fitted values are means on the scale of y / Ntrials for binomial-type
# likelihoods and y / E for the others, so the response is scaled to match.
# Returns `NULL` for a response that is not numeric, such as `inla.surv`.
inla_tidy_observed <- function(x) {
  fv <- x$summary.fitted.values
  if (is.null(fv) || is.null(x$.args$formula)) {
    return(NULL)
  }
  y <- tryCatch(
    eval(
      x$.args$formula[[2L]],
      x$.args$data,
      environment(x$.args$formula)
    ),
    error = function(e) NULL
  )
  if (is.data.frame(y)) {
    y <- as.matrix(y)
  }
  if (is.null(y) || !is.numeric(y) || !is.null(oldClass(y))) {
    return(NULL)
  }

  # Several likelihoods: one column for each, one value in each row
  if (is.matrix(y)) {
    family_id <- apply(!is.na(y), 1L, function(r) {
      if (any(r)) which(r)[1L] else 1L
    })
    observed <- y[cbind(seq_len(nrow(y)), family_id)]
  } else {
    family_id <- rep(1L, length(y))
    observed <- y
  }
  n <- length(observed)
  if (nrow(fv) < n) {
    return(NULL)
  }

  family <- x$.args$family[family_id]
  binomial <- grepl("binomial", family) & !grepl("nbinomial", family)
  scale <- rep(1, n)
  if (length(x$.args$Ntrials) > 0L) {
    scale[binomial] <- rep_len(x$.args$Ntrials, n)[binomial]
  }
  if (length(x$.args$E) > 0L) {
    scale[!binomial] <- rep_len(x$.args$E, n)[!binomial]
  }

  q <- inla_quantile_cols(fv)
  idx <- seq_len(n)
  label <- paste0(family, "[", family_id, "]")
  out <- data.frame(
    index = idx,
    family = factor(label, levels = unique(label[order(family_id)])),
    observed = observed / scale,
    mean = fv$mean[idx],
    lower = if (is.null(q)) NA_real_ else fv[[q[["lower"]]]][idx],
    upper = if (is.null(q)) NA_real_ else fv[[q[["upper"]]]][idx],
    stringsAsFactors = FALSE
  )
  out <- out[!is.na(out$observed), ]
  rownames(out) <- NULL
  out
}
