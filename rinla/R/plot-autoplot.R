#' ggplot2 plots of an INLA fit
#'
#' `autoplot()` method for a fitted `inla` object. It draws the same plots as
#' [plot.inla()] with `engine = "ggplot2"`, and is registered only when
#' `ggplot2` is installed.
#'
#' @param object A fitted `inla` object.
#' @param which The plots to draw. One or more of `"fixed"` (marginals of the
#'   fixed effects), `"lincomb"` (marginals of the linear combinations),
#'   `"hyper"` (marginals of the hyperparameters) and `"hyper_intern"` (the
#'   same on the internal scale). Plots with nothing to show are dropped.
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
#'   n <- 50
#'   dat <- data.frame(x = rnorm(n), id = rep(1:5, 10))
#'   dat$y <- 1 + dat$x + rnorm(5)[dat$id] + rnorm(n)
#'   fit <- inla(y ~ x + f(id, model = "iid"), data = dat)
#'   ggplot2::autoplot(fit, which = "hyper", prior = TRUE)
#' }
#' }
#' @exportS3Method ggplot2::autoplot
autoplot.inla <- function(
  object,
  which = c("fixed", "lincomb", "hyper"),
  prior = FALSE,
  ...
) {
  inla_check_engine("ggplot2")
  which <- match.arg(
    which,
    c("fixed", "lincomb", "hyper", "hyper_intern"),
    several.ok = TRUE
  )
  plots <- inla_plot_ggplot2(
    object,
    plot.fixed.effects = "fixed" %in% which,
    plot.lincomb = "lincomb" %in% which,
    plot.hyperparameters = any(c("hyper", "hyper_intern") %in% which),
    plot.prior = prior,
    intern = "hyper_intern" %in% which
  )
  plots <- new_inla_ggplots(plots[intersect(which, names(plots))])
  if (length(which) == 1L && length(plots) == 1L) {
    return(plots[[1L]])
  }
  plots
}
