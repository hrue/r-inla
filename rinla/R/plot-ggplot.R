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

## ----- Lists of plots --------------------------------------------------------

# A named list of ggplot objects, one for each panel set that base
# `plot.inla()` would draw on its own pages.
new_inla_ggplots <- function(plots) {
  plots <- plots[!vapply(plots, is.null, logical(1))]
  structure(plots, class = c("inla_ggplots", "list"))
}

#' @exportS3Method print inla_ggplots
print.inla_ggplots <- function(x, ...) {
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
  plot.hyperparameters = TRUE,
  plot.prior = FALSE,
  intern = FALSE,
  postscript = FALSE,
  pdf = FALSE,
  prefix = "inla.plots/figure-",
  ...
) {
  if (postscript && pdf) {
    stop("Only one of 'postscript' and 'pdf' can be generated at the time.")
  }

  marginal_plot <- function(type, title, intern = FALSE) {
    data <- inla_tidy_marginals(x, type, prior = plot.prior, intern = intern)
    if (is.null(data)) {
      return(NULL)
    }
    gg_marginals(data, title)
  }

  plots <- list()
  if (plot.fixed.effects) {
    plots$fixed <- marginal_plot("fixed", "Fixed effects")
  }
  if (plot.lincomb) {
    plots$lincomb <- marginal_plot("lincomb", "Linear combinations")
  }
  if (plot.hyperparameters) {
    plots$hyper <- marginal_plot("hyper", "Hyperparameters")
    if (intern) {
      plots$hyper_intern <- marginal_plot(
        "hyper",
        "Hyperparameters (internal scale)",
        intern = TRUE
      )
    }
  }
  plots <- new_inla_ggplots(plots)

  if (postscript || pdf) {
    files <- inla_ggplots_save(
      plots,
      prefix,
      device = if (pdf) "pdf" else "eps",
      ...
    )
    return(invisible(files))
  }
  plots
}
