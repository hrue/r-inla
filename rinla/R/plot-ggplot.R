# The ggplot2 engine for the plot methods. Each `gg_*()` renderer takes a tidy
# data frame from `plot-extract.R` and returns a ggplot object. ggplot2 is in
# Suggests, so every entry point checks for it with `inla_check_engine()`.

## ----- Engine ----------------------------------------------------------------

inla_plot_engines <- c("base", "ggplot2")

inla_check_engine <- function(engine) {
  if (
    !is.character(engine) ||
      length(engine) != 1L ||
      !engine %in% inla_plot_engines
  ) {
    stop(
      "'engine' must be one of: ",
      paste0("\"", inla_plot_engines, "\"", collapse = ", "),
      call. = FALSE
    )
  }
  if (engine == "ggplot2" && !requireNamespace("ggplot2", quietly = TRUE)) {
    stop(
      "engine = \"ggplot2\" needs the 'ggplot2' package. ",
      "Install it with install.packages(\"ggplot2\").",
      call. = FALSE
    )
  }
  engine
}

## ----- Marginals -------------------------------------------------------------

#' @importFrom rlang .data
gg_marginals <- function(data, title = NULL) {
  has_prior <- "prior" %in% data$curve
  p <- ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = .data$x,
      y = .data$density,
      colour = .data$curve,
      linetype = .data$curve
    )
  ) +
    ggplot2::geom_line() +
    ggplot2::facet_wrap(ggplot2::vars(.data$parameter), scales = "free") +
    ggplot2::scale_colour_manual(
      values = c(posterior = "black", prior = "#2166AC"),
      drop = TRUE
    ) +
    ggplot2::scale_linetype_manual(
      values = c(posterior = "solid", prior = "dashed"),
      drop = TRUE
    ) +
    ggplot2::labs(
      x = NULL,
      y = "Density",
      colour = NULL,
      linetype = NULL,
      title = title
    )
  if (has_prior) {
    p <- p + ggplot2::theme(legend.position = "bottom")
  } else {
    p <- p + ggplot2::guides(colour = "none", linetype = "none")
  }
  p
}

## ----- Random effects --------------------------------------------------------

# One plot for one random-effect term, faceted by replicate, group and part
# when there is more than one. Models with a natural order (`ordered = TRUE`,
# such as `rw1` or `ar1`) are drawn as a line with a band, other models as
# points with intervals, since a line would join unrelated elements. `sort = TRUE` gives a caterpillar plot,
# with the elements ranked by their posterior mean. `step = TRUE` draws step
# functions, for a baseline hazard.
gg_random <- function(
  data,
  title = NULL,
  sort = FALSE,
  ordered = FALSE,
  step = FALSE
) {
  data$panel <- inla_panel_labels(data)
  has_band <- !all(is.na(data$lower))
  x_lab <- if (step) "Time" else "ID"
  if (sort) {
    key <- if (is.null(data$panel)) rep(1L, nrow(data)) else data$panel
    ord <- order(key, data$mean)
    data <- data[ord, ]
    data$rank <- stats::ave(data$mean, key[ord], FUN = seq_along)
    p <- ggplot2::ggplot(data, ggplot2::aes(x = .data$rank, y = .data$mean))
    p <- p + inla_gg_points(has_band)
    x_lab <- "Rank"
  } else if (
    (ordered || step) && is.numeric(data$ID) && length(unique(data$ID)) > 1L
  ) {
    p <- ggplot2::ggplot(data, ggplot2::aes(x = .data$ID, y = .data$mean))
    if (step) {
      p <- p + ggplot2::geom_step()
      if (has_band) {
        p <- p +
          ggplot2::geom_step(
            ggplot2::aes(y = .data$lower),
            linetype = "dashed"
          ) +
          ggplot2::geom_step(ggplot2::aes(y = .data$upper), linetype = "dashed")
      }
    } else {
      if (has_band) {
        p <- p +
          ggplot2::geom_ribbon(
            ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
            alpha = 0.25
          )
      }
      p <- p + ggplot2::geom_line()
    }
  } else {
    data$ID <- factor(data$ID, levels = unique(data$ID))
    p <- ggplot2::ggplot(data, ggplot2::aes(x = .data$ID, y = .data$mean))
    p <- p + inla_gg_points(has_band)
  }
  if (!is.null(data$panel)) {
    p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$panel))
  }
  p + ggplot2::labs(x = x_lab, y = NULL, title = title)
}

# Latent models whose elements have a natural order, by the model labels
# in `model.random`. Unknown labels count as unordered.
inla_is_ordered_model <- function(label) {
  ordered <- c(
    "rw1",
    "rw2",
    "crw2",
    "prw2",
    "seasonal",
    "ar1",
    "ar1c",
    "ar(p)",
    "ornstein-uhlenbeck",
    "fgn",
    "fgn2"
  )
  tolower(sub(" model$", "", label)) %in% ordered
}

inla_gg_points <- function(has_band) {
  if (has_band) {
    ggplot2::geom_pointrange(
      ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
      size = 0.2
    )
  } else {
    ggplot2::geom_point()
  }
}

# Facet labels such as "replicate 2, group 1", using only the dimensions that
# have more than one level. `NULL` if there is a single panel.
inla_panel_labels <- function(data) {
  dims <- c("replicate", "group", "part")
  dims <- dims[vapply(
    dims,
    function(d) length(unique(data[[d]])) > 1L,
    logical(1)
  )]
  if (length(dims) == 0L) {
    return(NULL)
  }
  labels <- lapply(dims, function(d) paste(d, data[[d]]))
  labels <- do.call(paste, c(labels, sep = ", "))
  factor(labels, levels = unique(labels))
}

## ----- Linear predictor ------------------------------------------------------

gg_predictor <- function(data, title = NULL) {
  p <- ggplot2::ggplot(data, ggplot2::aes(x = .data$index, y = .data$mean))
  if (!all(is.na(data$lower))) {
    p <- p +
      ggplot2::geom_ribbon(
        ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
        alpha = 0.25
      )
  }
  p <- p + ggplot2::geom_line()
  if (nlevels(data$block) > 1L) {
    p <- p +
      ggplot2::facet_grid(
        rows = ggplot2::vars(.data$scale),
        cols = ggplot2::vars(.data$block),
        scales = "free"
      )
  } else {
    p <- p +
      ggplot2::facet_wrap(
        ggplot2::vars(.data$scale),
        ncol = 1,
        scales = "free_y"
      )
  }
  p + ggplot2::labs(x = "Index", y = NULL, title = title)
}

## ----- Intervals -------------------------------------------------------------

gg_intervals <- function(data, title = NULL) {
  p <- ggplot2::ggplot(
    data,
    ggplot2::aes(x = .data$mean, y = .data$parameter)
  ) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50")
  if (!all(is.na(data$lower))) {
    p <- p +
      ggplot2::geom_pointrange(
        ggplot2::aes(xmin = .data$lower, xmax = .data$upper),
        size = 0.2
      )
  } else {
    p <- p + ggplot2::geom_point()
  }
  if (nlevels(data$type) > 1L) {
    p <- p +
      ggplot2::facet_wrap(ggplot2::vars(.data$type), ncol = 1, scales = "free")
  }
  if (is.null(title)) {
    level <- attr(data, "level")
    title <- if (is.null(level)) {
      "Posterior means"
    } else {
      paste0(
        "Posterior means with ",
        format(100 * diff(level)),
        "% credible intervals"
      )
    }
  }
  p + ggplot2::labs(x = NULL, y = NULL, title = title)
}

## ----- CPO and PIT -----------------------------------------------------------

# Facet by likelihood when there is more than one.
inla_gg_family_facets <- function(data, scales = "fixed") {
  if (nlevels(droplevels(data$family)) > 1L) {
    ggplot2::facet_wrap(ggplot2::vars(.data$family), scales = scales)
  }
}

gg_pit <- function(data, title = "PIT histogram") {
  bins <- max(20L, min(round(nrow(data) / 10L), 100L))
  ggplot2::ggplot(data, ggplot2::aes(x = .data$pit)) +
    ggplot2::geom_histogram(
      ggplot2::aes(y = ggplot2::after_stat(density)),
      bins = bins,
      boundary = 0,
      fill = "grey60",
      colour = "white"
    ) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed") +
    inla_gg_family_facets(data) +
    ggplot2::scale_x_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = "PIT", y = "Density", title = title)
}

# Sorted PIT values against uniform quantiles, with a band of +/- 2 standard
# deviations of the uniform order statistics.
gg_pit_qq <- function(data, title = "PIT against the uniform distribution") {
  pieces <- lapply(split(data, droplevels(data$family)), function(d) {
    n <- nrow(d)
    p <- (seq_len(n) - 0.5) / n
    data.frame(
      family = d$family[1L],
      expected = p,
      observed = sort(d$pit),
      lower = p - 2 * sqrt(p * (1 - p) / n),
      upper = p + 2 * sqrt(p * (1 - p) / n)
    )
  })
  qq <- do.call(rbind, pieces)
  ggplot2::ggplot(qq, ggplot2::aes(x = .data$expected, y = .data$observed)) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
      alpha = 0.25
    ) +
    ggplot2::geom_abline(linetype = "dashed") +
    ggplot2::geom_point(size = 0.8) +
    inla_gg_family_facets(qq) +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::labs(x = "Uniform quantile", y = "PIT", title = title)
}

gg_cpo <- function(data, title = "CPO values") {
  p <- ggplot2::ggplot(data, ggplot2::aes(x = .data$index, y = .data$cpo))
  if (any(data$failure)) {
    p <- p +
      ggplot2::geom_point(ggplot2::aes(colour = .data$failure), size = 0.8) +
      ggplot2::scale_colour_manual(
        values = c("FALSE" = "black", "TRUE" = "#B2182B"),
        labels = c("FALSE" = "ok", "TRUE" = "failed"),
        name = NULL
      )
  } else {
    p <- p + ggplot2::geom_point(size = 0.8)
  }
  p +
    inla_gg_family_facets(data, scales = "free") +
    ggplot2::labs(x = "Index", y = "CPO", title = title)
}

## ----- Kolmogorov-Smirnov ----------------------------------------------------

# With `diff = TRUE` the scaled deviation (Fn - F) sqrt(n), otherwise Fn
# against F, as in `inla.ks.plot()`. The band is +/- 2 standard deviations
# under the null hypothesis and the dotted lines mark the K-S statistic.
gg_ks <- function(data, diff = TRUE) {
  stat <- attr(data, "statistic")
  n <- attr(data, "n")
  test <- attr(data, "test")
  if (diff) {
    p <- ggplot2::ggplot(data, ggplot2::aes(x = .data$f)) +
      ggplot2::geom_ribbon(
        ggplot2::aes(x = .data$fn, ymin = -.data$band, ymax = .data$band),
        alpha = 0.25
      ) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
      ggplot2::geom_hline(yintercept = c(-stat, stat), linetype = "dotted") +
      ggplot2::geom_line(ggplot2::aes(y = .data$deviation)) +
      ggplot2::labs(y = "(Fn - F) sqrt(n)")
  } else {
    p <- ggplot2::ggplot(data, ggplot2::aes(x = .data$f)) +
      ggplot2::geom_ribbon(
        ggplot2::aes(
          x = .data$fn,
          ymin = .data$fn - .data$band / sqrt(n),
          ymax = .data$fn + .data$band / sqrt(n)
        ),
        alpha = 0.25
      ) +
      ggplot2::geom_abline(linetype = "dashed") +
      ggplot2::geom_abline(
        intercept = c(-stat, stat) / sqrt(n),
        linetype = "dotted"
      ) +
      ggplot2::geom_line(ggplot2::aes(y = .data$fn)) +
      ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
      ggplot2::labs(y = "Fn and F")
  }
  p +
    ggplot2::labs(
      x = "Quantile",
      title = "Kolmogorov-Smirnov test",
      subtitle = paste0("p-value = ", format.pval(test$p.value, digits = 3))
    )
}

## ----- Optimiser trace -------------------------------------------------------

gg_opt_trace <- function(data, title = "Optimiser trace") {
  ggplot2::ggplot(data, ggplot2::aes(x = .data$nfunc, y = .data$value)) +
    ggplot2::geom_line() +
    ggplot2::geom_point(size = 0.8) +
    ggplot2::facet_wrap(
      ggplot2::vars(.data$series),
      ncol = 1,
      scales = "free_y"
    ) +
    ggplot2::labs(x = "Function evaluations", y = NULL, title = title)
}

## ----- Sparsity patterns -----------------------------------------------------

# Non-zero entries as tiles, row 1 at the top, as a matrix is printed.
gg_pattern <- function(data, title = NULL) {
  p <- ggplot2::ggplot(data, ggplot2::aes(x = .data$col, y = .data$row))
  if (length(unique(data$value)) > 1L) {
    p <- p +
      ggplot2::geom_tile(ggplot2::aes(fill = .data$value)) +
      ggplot2::scale_fill_gradient(
        low = "grey80",
        high = "black",
        limits = c(0, 1),
        guide = "none"
      )
  } else {
    p <- p + ggplot2::geom_tile(fill = "black")
  }
  if (!is.null(data$panel) && nlevels(data$panel) > 1L) {
    p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$panel), scales = "free")
  }
  p +
    ggplot2::scale_y_reverse() +
    ggplot2::coord_equal() +
    ggplot2::labs(x = NULL, y = NULL, title = title)
}

## ----- Survival data ---------------------------------------------------------

gg_surv <- function(data, title = NULL) {
  ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = data$segments,
      ggplot2::aes(
        x = .data$start,
        xend = .data$end,
        y = .data$id,
        yend = .data$id
      ),
      colour = "grey40"
    ) +
    ggplot2::geom_point(
      data = data$markers,
      ggplot2::aes(
        x = .data$x,
        y = .data$id,
        shape = .data$type,
        colour = .data$type
      )
    ) +
    ggplot2::labs(
      x = "Time",
      y = NULL,
      shape = NULL,
      colour = NULL,
      title = title
    ) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank()
    )
}

## ----- One marginal ----------------------------------------------------------

# One posterior marginal, with its central credible interval shaded.
gg_marginal <- function(marginal, level = 0.95, trim = 0.001, len = 1001L) {
  xy <- inla_marginal_xy(marginal, trim = trim, len = len)
  data <- data.frame(x = xy$x, density = xy$y)
  lim <- inla.qmarginal(c(1 - level, 1 + level) / 2, marginal)
  band <- data[data$x >= lim[1] & data$x <= lim[2], ]
  ggplot2::ggplot(data, ggplot2::aes(x = .data$x, y = .data$density)) +
    ggplot2::geom_area(data = band, alpha = 0.25) +
    ggplot2::geom_line() +
    ggplot2::labs(x = NULL, y = "Density")
}

## ----- Observed and fitted ---------------------------------------------------

gg_observed <- function(data, title = "Observed against fitted values") {
  p <- ggplot2::ggplot(data, ggplot2::aes(x = .data$observed, y = .data$mean))
  if (!all(is.na(data$lower))) {
    p <- p +
      ggplot2::geom_linerange(
        ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
        alpha = 0.3
      )
  }
  p +
    ggplot2::geom_abline(linetype = "dashed") +
    ggplot2::geom_point(size = 0.8) +
    inla_gg_family_facets(data, scales = "free") +
    ggplot2::labs(x = "Observed", y = "Fitted", title = title)
}

## ----- Lists of plots --------------------------------------------------------

# A named list of ggplot objects, one for each panel set that base
# `plot.inla()` would draw on its own pages.
# The attribute "kind" says which view each plot is (`"fixed"`, `"random"`,
# ...), so that `autoplot()` can select views.
new_inla_ggplots <- function(plots, kind = names(plots)) {
  keep <- !vapply(plots, is.null, logical(1))
  structure(
    plots[keep],
    kind = unname(kind[keep]),
    class = c("inla_ggplots", "list")
  )
}

# With `ask = TRUE`, R asks for <Return> before each new plot, as `plot.lm()`
# does. Only on an interactive device, so knitr and scripts never wait.
#' @exportS3Method print inla_ggplots
print.inla_ggplots <- function(x, ask = FALSE, ...) {
  if (ask && length(x) > 1L && grDevices::dev.interactive(orNone = TRUE)) {
    old <- grDevices::devAskNewPage(TRUE)
    on.exit(grDevices::devAskNewPage(old))
  }
  for (p in x) {
    print(p)
  }
  invisible(x)
}

# Save each plot to its own file `<prefix><name>.<device>`, as base
# `plot.inla()` does with `pdf = TRUE` or `postscript = TRUE`.
inla_ggplots_save <- function(plots, prefix, device = c("pdf", "eps"), ...) {
  device <- match.arg(device)
  dir <- dirname(prefix)
  if (nchar(dir) > 0L && !dir.exists(dir)) {
    dir.create(dir, recursive = TRUE)
  }
  files <- paste0(prefix, names(plots), ".", device)
  for (i in seq_along(plots)) {
    ggplot2::ggsave(files[i], plots[[i]], device = device, ...)
  }
  files
}

## ----- plot.inla() -----------------------------------------------------------

# The ggplot2 branch of `plot.inla()`. It takes the same switches and returns
# one ggplot for each panel set that base graphics draws on its own pages.
inla_plot_ggplot2 <- function(
  x,
  plot.fixed.effects = TRUE,
  plot.lincomb = TRUE,
  plot.random.effects = TRUE,
  plot.hyperparameters = TRUE,
  plot.predictor = TRUE,
  plot.q = TRUE,
  plot.cpo = TRUE,
  plot.opt.trace = FALSE,
  plot.prior = FALSE,
  plot.intervals = FALSE,
  plot.caterpillar = FALSE,
  plot.fitted.observed = FALSE,
  intern = FALSE,
  postscript = FALSE,
  pdf = FALSE,
  prefix = "inla.plots/figure-",
  ask = FALSE,
  ...
) {
  if (postscript && pdf) {
    stop("Only one of 'postscript' and 'pdf' can be generated at the time.")
  }

  plots <- list()
  kind <- character()
  add <- function(name, view, plot) {
    if (!is.null(plot)) {
      plots[[name]] <<- plot
      kind[[name]] <<- view
    }
  }
  marginal_plot <- function(type, title, intern = FALSE) {
    data <- inla_tidy_marginals(x, type, prior = plot.prior, intern = intern)
    if (is.null(data)) NULL else gg_marginals(data, title)
  }
  random_plots <- function(view, sort) {
    terms <- names(x$summary.random)
    for (i in seq_along(terms)) {
      term <- terms[i]
      plot <- gg_random(
        inla_tidy_random(x, term),
        inla.nameunfix(term),
        sort = sort,
        ordered = inla_is_ordered_model(x$model.random[i]),
        step = grepl("^baseline.*hazard$", term)
      )
      add(paste0(view, "_", term), view, plot)
    }
  }

  if (plot.fixed.effects) {
    add("fixed", "fixed", marginal_plot("fixed", "Fixed effects"))
  }
  if (plot.lincomb) {
    add("lincomb", "lincomb", marginal_plot("lincomb", "Linear combinations"))
  }
  if (plot.random.effects) {
    random_plots("random", sort = FALSE)
  }
  if (plot.hyperparameters) {
    add("hyper", "hyper", marginal_plot("hyper", "Hyperparameters"))
    if (intern) {
      add(
        "hyper_intern",
        "hyper_intern",
        marginal_plot(
          "hyper",
          "Hyperparameters (internal scale)",
          intern = TRUE
        )
      )
    }
  }
  if (plot.predictor) {
    data <- inla_tidy_predictor(x)
    add("predictor", "predictor", if (!is.null(data)) gg_predictor(data))
  }
  if (plot.cpo) {
    data <- inla_tidy_cpo(x)
    if (!is.null(data)) {
      add("pit", "pit", gg_pit(data))
      add("pit_qq", "pit_qq", gg_pit_qq(data))
      add("cpo", "cpo", gg_cpo(data))
    }
  }
  if (plot.opt.trace) {
    data <- inla_tidy_opt_trace(x)
    add("opt_trace", "opt_trace", if (!is.null(data)) gg_opt_trace(data))
  }
  if (plot.q && !is.null(x$Q)) {
    data <- inla_tidy_precision(x)
    add("precision", "precision", if (!is.null(data)) gg_pattern(data))
  }
  if (plot.intervals) {
    data <- inla_tidy_intervals(x)
    add("intervals", "intervals", if (!is.null(data)) gg_intervals(data))
  }
  if (plot.caterpillar) {
    random_plots("caterpillar", sort = TRUE)
  }
  if (plot.fitted.observed) {
    data <- inla_tidy_observed(x)
    add("observed", "observed", if (!is.null(data)) gg_observed(data))
  }
  plots <- new_inla_ggplots(plots, kind)

  if (postscript || pdf) {
    files <- inla_ggplots_save(
      plots,
      prefix,
      device = if (pdf) "pdf" else "eps",
      ...
    )
    return(invisible(files))
  }
  if (ask) {
    print(plots, ask = TRUE)
    return(invisible(plots))
  }
  plots
}
