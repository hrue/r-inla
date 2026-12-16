#' ggplot2 plots of an INLA fit
#'
#' `autoplot()` is the standard `ggplot2` function to plot an object. For a
#' fitted `inla` object it gives the same plots as
#' `plot(x, engine = "ggplot2")`, see [plot.inla()], selected by name with
#' `which`.
#'
#' `autoplot()` belongs to `ggplot2`, not to INLA. Attach `ggplot2` first with
#' `library(ggplot2)`, or call `ggplot2::autoplot(fit)`. Without that, R gives
#' "could not find function". INLA registers this method only when `ggplot2` is
#' installed.
#'
#' The two ways differ in how plots are selected and in whether they draw.
#' `plot()` uses the `plot.*` switches, draws the plots as INLA always has, and
#' returns the list invisibly. `autoplot()` uses `which` and returns the plots
#' without drawing them, as `ggplot2` functions do: a single `ggplot` when
#' `which` names one plot.
#'
#' @param object A fitted `inla` object.
#' @param which The plots to draw. One or more of `"fixed"` (marginals of the
#'   fixed effects), `"lincomb"` (marginals of the linear combinations),
#'   `"random"` (one plot for each random effect), `"hyper"` (marginals of the
#'   hyperparameters), `"hyper_intern"` (the same on the internal scale),
#'   `"predictor"` (linear predictor and fitted values), `"pit"` (PIT
#'   histogram), `"pit_qq"` (PIT against uniform quantiles), `"cpo"` (CPO
#'   values), `"opt_trace"` (trace of the mode search), `"precision"` (non-zero
#'   pattern of the precision matrix, if the fit has one), `"intervals"`
#'   (posterior intervals of the fixed effects and linear combinations),
#'   `"caterpillar"` (random effects ranked by posterior mean) and `"observed"`
#'   (observed responses against fitted values, see [plot.inla()]). Plots with
#'   nothing to show are dropped.
#' @param prior Logical. Draw the prior density over the posterior marginals of
#'   the fixed effects and the hyperparameters.
#' @param ... Not used.
#' @return A `ggplot` object when `which` names one plot. Otherwise a named
#'   list of `ggplot` objects (class `inla_ggplots`), which print one after
#'   another.
#' @seealso [plot.inla()]
#' @examples
#' \donttest{
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   library(ggplot2)
#'   n <- 50
#'   dat <- data.frame(x = rnorm(n), id = rep(1:5, 10))
#'   dat$y <- 1 + dat$x + rnorm(5)[dat$id] + rnorm(n)
#'   fit <- inla(y ~ x + f(id, model = "iid"), data = dat)
#'
#'   # One plot, which can be changed with +
#'   autoplot(fit, which = "hyper", prior = TRUE) + theme_bw()
#'
#'   # The same plots, drawn by plot() and kept as a list
#'   p <- plot(fit, engine = "ggplot2", plot.prior = TRUE)
#'   p$hyper + theme_bw()
#' }
#' }
#' @exportS3Method ggplot2::autoplot
autoplot.inla <- function(
  object,
  which = c(
    "fixed",
    "lincomb",
    "random",
    "hyper",
    "predictor",
    "pit",
    "pit_qq",
    "cpo",
    "precision"
  ),
  prior = FALSE,
  ...
) {
  inla_check_engine("ggplot2")
  views <- c(
    "fixed",
    "lincomb",
    "random",
    "hyper",
    "hyper_intern",
    "predictor",
    "pit",
    "pit_qq",
    "cpo",
    "opt_trace",
    "precision",
    "intervals",
    "caterpillar",
    "observed"
  )
  which <- match.arg(which, views, several.ok = TRUE)
  plots <- inla_plot_ggplot2(
    object,
    plot.fixed.effects = "fixed" %in% which,
    plot.lincomb = "lincomb" %in% which,
    plot.random.effects = "random" %in% which,
    plot.hyperparameters = any(c("hyper", "hyper_intern") %in% which),
    plot.predictor = "predictor" %in% which,
    plot.q = "precision" %in% which,
    plot.cpo = any(c("pit", "pit_qq", "cpo") %in% which),
    plot.opt.trace = "opt_trace" %in% which,
    plot.prior = prior,
    plot.intervals = "intervals" %in% which,
    plot.caterpillar = "caterpillar" %in% which,
    plot.fitted.observed = "observed" %in% which,
    intern = "hyper_intern" %in% which
  )
  keep <- attr(plots, "kind") %in% which
  plots <- new_inla_ggplots(plots[keep], attr(plots, "kind")[keep])
  if (length(which) == 1L && length(plots) == 1L) {
    return(plots[[1L]])
  }
  plots
}
