#' Power over a grid of numbers of networks and network sizes
#'
#' Evaluates the power of each term's test, as in [pow_curve()], for every
#' combination of a number of networks `n` and a network size in `net_sizes`.
#' It answers a question [pow_curve()] cannot: whether a study is better off
#' with more networks or with larger ones.
#'
#' For each size in `net_sizes`, the size distribution of the prior is replaced
#' by that single size, the information per network is estimated with
#' [pow_information()], and the power at every `n` follows in closed form (see
#' [pow_curve()]). The expensive step is the simulation, which runs once per
#' size, so adding values to `n` is free while adding sizes is not. For the
#' regular ERGM, the default, the edges coefficient is calibrated to the mean
#' degree separately at each size (see [pow_calibrate()]).
#'
#' This is how `ergmpow` gives power as a function of network size. The
#' information depends on the number of nodes through the covariance of the
#' statistics, so there is no closed form for the size that reaches a target
#' power; the grid approximates it by computing power at successive sizes. A
#' single network is the special case `n = 1`, which gives the power of a
#' single-network study at each size. `ergmpow` does not yet return the number
#' of nodes such a study needs, the way [pow_calc()] returns a number of
#' networks; extending it to that case is under consideration. Analytic power
#' is least accurate for networks of fewer than about 50 nodes, especially
#' dense ones, where it tends to be too generous: check such sizes with
#' [pow_empirical()] (see `vignette("how-power-is-calculated")`).
#'
#' With `plot = TRUE` the power curves of all the terms are drawn in one
#' figure, which is easy to read for a parsimonious model and cluttered for one
#' with many terms. In the latter case, subset the returned data frame and plot
#' the terms of interest yourself.
#'
#' @section Parallelism:
#'
#' The sizes are independent, so they can run on several workers. Pass a
#' cluster in `cl` (from [parallel::makeCluster()]) or a number of local workers
#' in `ncores`; with neither, they run one after the other. The workers need
#' \pkg{ergmpow} and its dependencies installed. They are given the calling
#' session's library paths and \pkg{ergmpow} is loaded on them for you (from
#' source, if you have it loaded with `devtools::load_all()`), or an error says
#' why that was not possible.
#'
#' Fine grids take a while. With the prior of the examples, every size from 20
#' to 50 nodes for 1 to 20 networks takes a few minutes on four workers,
#'
#' ```r
#' pow_grid(
#'   net_desc ~ 0.1 * nodematch('gender') + 0.5 * gwesp(0.5, fixed = TRUE),
#'   n         = 1:20,
#'   net_sizes = 20:50,
#'   ncores    = 4
#' )
#' ```
#'
#' and a larger study, 1 to 50 networks of 30 to 400 nodes, about 20 minutes:
#'
#' ```r
#' pow_grid(
#'   net_desc ~ 0.1 * nodematch('gender') + 0.5 * gwesp(0.5, fixed = TRUE) +
#'     2 * mutual,
#'   n         = 1:50,
#'   net_sizes = 30:400,
#'   ncores    = 4
#' )
#' ```
#'
#' @section Optional packages:
#'
#' Both are in `Suggests`, and neither is needed to get the results.
#'
#' * \pkg{parabar} adds a progress bar. It is used when installed, `cl` is
#'   `NULL` and `ncores > 1`, and then it starts and stops the workers. Without
#'   it, `ncores` starts a plain [parallel::makeCluster()] cluster instead.
#' * \pkg{plotly} draws the interactive figure of `plot = TRUE`. Without it the
#'   figure is skipped, with a warning, and the data frame is returned as usual.
#'
#' @param x A design formula `prior ~ effect sizes`, for example
#'   `net_desc ~ 0.1 * nodematch('gender') + 0.5 * gwesp(0.5, fixed = TRUE)`,
#'   where `net_desc` comes from [pow_net_prior()] and the right-hand side
#'   follows the rules of [pow_spec()]. The prior's own size distribution is
#'   ignored: each size in `net_sizes` takes its place. Node attributes given
#'   node by node (see "Fixed values" in [pow_net_prior()]) fix the size, so
#'   they are an error here.
#' @param n Numbers of networks (sample sizes) to evaluate the power at.
#' @param net_sizes Network sizes (numbers of nodes) to evaluate the power at.
#'   Sizes below five are raised to five, as in [pow_net_prior()].
#' @param alpha Significance level of the tests.
#' @param plot Whether to draw a 3D scatter plot of the power against the
#'   number of networks and the network size, one colour per term. Needs
#'   \pkg{plotly}. Defaults to `TRUE` in an interactive session only.
#' @param ncores Number of local workers to run the sizes on when `cl` is
#'   `NULL`. The default, `1L`, runs them one after the other.
#' @param cl Optional cluster made with [parallel::makeCluster()] to run the
#'   sizes on. Overrides `ncores`. See "Parallelism".
#' @param ... Simulation settings passed to [pow_information()]: `n_setups` (the
#'   number of sampled networks),
#'   `n_draws`, `burnin` and `interval`.
#'
#' @return A data frame with one row per term, number of networks and network
#'   size: the `term`, `n`, `power` and `se` columns of [pow_curve()], plus
#'   `net_size`, the number of nodes. If `plot = TRUE` and \pkg{plotly} is
#'   available the figure is also printed.
#'
#' @seealso [pow_curve()] for the power over `n` at the prior's own sizes.
#'
#' @examples
#' \donttest{
#' net_desc <- pow_net_prior(
#'   size           ~ uniform(20, 100),
#'   mean_degree    ~ uniform(3, 6),
#'   node('gender') ~ binomial(n = 2, p = 0.5),
#'   node('age')    ~ normal(mean = 30, sd = 5),
#'   directed       = TRUE,
#'   conditional    = TRUE
#' )
#'
#' # 1 to 20 networks, each of 20 to 50 nodes (a handful of sizes here to
#' # keep the example short)
#' pow_grid(
#'   net_desc ~ 0.1 * nodematch('gender') + 0.5 * gwesp(0.5, fixed = TRUE),
#'   n         = 1:20,
#'   net_sizes = c(20, 35, 50),
#'   plot      = FALSE,
#'   n_setups  = 10
#' )
#'
#' # The same on two local workers, with a few more sizes; see "Parallelism"
#' # for larger grids
#' pow_grid(
#'   net_desc ~ 0.1 * nodematch('gender') + 0.5 * gwesp(0.5, fixed = TRUE),
#'   n         = 1:20,
#'   net_sizes = seq(20, 50, by = 10),
#'   plot      = FALSE,
#'   ncores    = 2,
#'   n_setups  = 10
#' )
#' }
#' @export
pow_grid <- function(
    x,
    n,
    net_sizes,
    alpha  = 0.05,
    plot   = interactive(),
    ncores = 1L,
    cl     = NULL,
    ...
) {
  stopifnot(
    is.numeric(n), length(n) >= 1L, all(n > 0),
    is.numeric(net_sizes), length(net_sizes) >= 1L, all(net_sizes > 0),
    is.numeric(alpha), length(alpha) == 1L, alpha > 0, alpha < 1,
    is.logical(plot), length(plot) == 1L, !is.na(plot),
    is.numeric(ncores), length(ncores) == 1L, ncores >= 1,
    is.null(cl) || inherits(cl, "cluster")
  )
  if (!inherits(x, "formula") || length(x) != 3L) {
    stop("`x` must be a design formula such as ",
         "`net_desc ~ 2 * mutual + 1 * nodematch('gender')`.", call. = FALSE)
  }
  prior <- eval(x[[2L]], environment(x))
  if (!inherits(prior, "pow_net_prior")) {
    stop("The left-hand side of the design formula must be a prior from ",
         "pow_net_prior(); got an object of class `", class(prior)[1L], "`.",
         call. = FALSE)
  }
  spec <- pow_parse_spec(x[[3L]], env = environment(x))
  fixed <- names(Filter(pow_per_node, prior$nodes))
  if (length(fixed)) {
    stop("`pow_grid()` varies the network size, which the values of ",
         paste0("`node('", fixed, "')`", collapse = ", "), ", one per node, ",
         "fix. Use pow_curve() for power at the networks they describe.",
         call. = FALSE)
  }

  # Checked now rather than after a long run, so that a missing package costs
  # a warning and not the results.
  if (plot && !requireNamespace("plotly", quietly = TRUE)) {
    warning("Package 'plotly' is needed for `plot = TRUE`; skipping the plot.",
            call. = FALSE)
    plot <- FALSE
  }

  # Power at every `n` for one network size.
  one_size <- function(size, ...) {
    prior$size <- pow_dist_make("fixed", size)
    out <- pow_information(prior, spec, ...) |> pow_curve(n = n, alpha = alpha)
    out$net_size <- size
    out
  }

  use_parabar <- is.null(cl) && ncores > 1 &&
    requireNamespace("parabar", quietly = TRUE)
  experiments <- if (use_parabar) {
    backend <- parabar::start_backend(
      cores        = ncores,
      cluster_type = "psock",
      backend_type = "async"
    )
    on.exit(parabar::stop_backend(backend), add = TRUE)
    pow_backend_ready(backend)
    parabar::par_lapply(backend, net_sizes, one_size, ...)
  } else {
    pow_lapply(net_sizes, one_size, ..., cl = cl, ncores = as.integer(ncores))
  }

  out <- do.call(rbind, experiments)
  rownames(out) <- NULL

  if (plot) {
    plotly::plot_ly(
      out,
      x     = ~n,
      y     = ~net_size,
      z     = ~power,
      color = ~term,
      size  = ~power,
      sizes = c(10, 250)
    ) |>
      plotly::add_markers() |>
      plotly::layout(
        scene = list(
          xaxis = list(title = "Net. Number"),
          yaxis = list(title = "Node Number"),
          zaxis = list(title = "Power")
        )
      ) |>
      print()
  }

  out
}
