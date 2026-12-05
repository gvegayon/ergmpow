# Generated using AI (Claude). Not yet reviewed by a human.

# Information-matrix power ------------------------------------------------------
#
# Power for a Wald test depends on the data only through the standard error of
# the estimate, and the standard error is the inverse square root of the Fisher
# information. For a conditional ERGM the information about theta carried by one
# network is the covariance of its statistics under the model, so it can be
# estimated by simulating from the model at the true theta -- no fit needed.
# Averaged over the prior, it gives the information per network; n networks
# carry n times that, and power and the required n follow in closed form.

#' Estimate the information per network
#'
#' Monte Carlo estimate of the Fisher information that one network, drawn from
#' `prior`, carries about the effect sizes in `spec`. This is the simulation step
#' behind [pow_calc()] and [pow_curve()]. Compute it once and pass it to both to
#' ask several questions about the same design without simulating again.
#'
#' @section The information of one network:
#'
#' Network \eqn{i} has \eqn{N_i} nodes, nodal attributes \eqn{x_i}, and is
#' conditioned on its edge count \eqn{m_i}. Under the conditional ERGM
#'
#' \deqn{P(Y_i = y \mid |y| = m_i) \propto \exp\{\theta^\top s(y)\},}
#'
#' the log-likelihood is \eqn{\theta^\top s(y) - \log\kappa(\theta)}, and its
#' second derivative does not depend on \eqn{y}. The Fisher information is
#' therefore exactly the covariance of the statistics,
#'
#' \deqn{I(\theta \mid N_i, m_i, x_i) =
#'   \mathrm{Cov}_\theta\big[s(Y) \mid |Y| = m_i\big].}
#'
#' @section The calibrated mode:
#'
#' When the prior has `edges_logn` (see [pow_net_prior()]), networks are not
#' conditioned on their edge count. The edges coefficient is first calibrated to
#' the target mean degree with [pow_calibrate()], unless a `calibration` is
#' given, and network \eqn{i} is then simulated from the unconditional ERGM with
#' edges coefficient \eqn{\theta_e + \beta \log N_i}. The information is again
#' the covariance of the statistics, now with `edges` among them:
#'
#' \deqn{I(\theta_e, \theta \mid N_i, x_i) =
#'   \mathrm{Cov}\big[(\mathrm{edges}(Y), s(Y))\big].}
#'
#' \eqn{\theta_e} is a nuisance parameter. [pow_calc()] and [pow_curve()] take
#' the full inverse of \eqn{\bar I}, which accounts for estimating it, and
#' report only the terms of `spec`. The analysis this assumes is one pooled
#' ERGM with a shared edges coefficient, the \eqn{\beta \log N_i} offset, and
#' shared effects.
#'
#' @section Averaging over the prior:
#'
#' A study samples its networks independently from the prior, so on average each
#' network contributes
#'
#' \deqn{\bar I = \mathbb{E}_{\text{prior}}\big[I(\theta \mid N, m, x)\big],}
#'
#' and \eqn{n} networks carry \eqn{n \bar I}. The estimate is:
#'
#' 1. Draw `n_setups` sampled networks from the prior. A sampled network is one
#'    network a study might observe: a size \eqn{N_j}, a mean degree
#'    \eqn{k_j} (which fixes \eqn{m_j = \mathrm{round}(k_j N_j / 2)}, or
#'    \eqn{\mathrm{round}(k_j N_j)} if directed) and nodal attributes
#'    \eqn{x_j}. It describes one network, not a study: the number of networks
#'    in a study, \eqn{n}, enters only afterwards, through \eqn{n \bar I}.
#' 2. For each sampled network, run the conditional MCMC at \eqn{\theta} (the same
#'    sampler as [pow_sim_networks()]) and record the statistics of `n_draws`
#'    networks, `interval` steps apart, after `burnin` steps.
#' 3. Take the sample covariance \eqn{\hat I_j} of those statistics.
#' 4. Average: \eqn{\hat{\bar I} = \frac{1}{J}\sum_j \hat I_j}.
#'
#' No model is fitted at any point, which is why this takes seconds where
#' [pow_empirical()] takes hours.
#'
#' A sampled network whose simulation fails is skipped, and the number skipped
#' is reported. A sampled network can also have zero variance in some statistic (`nodematch`
#' when every node got the same attribute, for instance). That is legitimate,
#' since such a network really carries no information about that term, and it is
#' kept.
#'
#' @section Monte Carlo error:
#'
#' \eqn{\hat{\bar I}} is an average of `n_setups` independent covariance
#' estimates, one per sampled network. Its error falls with more sampled networks
#' (variation across the prior) and more draws per sampled network (variation
#' within one). [pow_calc()] reports a jackknife standard error over the sampled
#' networks for the required sample size, which captures both.
#'
#' @param prior A `pow_net_prior`, from [pow_net_prior()]. Its directedness and
#'   nodal attributes decide which terms of `spec` are valid.
#' @param spec A model specification, from [pow_spec()]. Its effect sizes are
#'   the values the information is evaluated at.
#' @param n_setups Number of sampled networks drawn from the prior, each a size,
#'   mean degree and set of attributes. It sets the precision of the estimate,
#'   not the number of networks in the study.
#' @param n_draws Networks simulated from the ERGM per sampled network to
#'   estimate its covariance.
#' @param burnin MCMC steps before the first draw for each sampled network.
#' @param interval MCMC steps between draws.
#' @param calibration For a prior in the calibrated mode, the result of
#'   [pow_calibrate()] for the same prior and `spec`. When `NULL`, the
#'   calibration is run with its default settings.
#'
#' @return An object of class `pow_information`: a list with
#'   * `info`: the \eqn{K \times K} matrix \eqn{\hat{\bar I}}, one row and
#'     column per statistic, named as `ergm` names it, in the order of `spec`;
#'   * `theta`: the effect sizes, one per statistic, with the same names;
#'   * `setups`: the covariances \eqn{\hat I_j}, one per sampled network, as a
#'     list;
#'   * `prior`, `spec`: the inputs;
#'   * `failed`: the number of sampled networks whose simulation failed;
#'   * `calibration`: the `pow_calibration` used, or `NULL` in the conditional
#'     mode. Its statistics then include `edges`, first;
#'   * `mean_degree`: in the calibrated mode, the average mean degree of the
#'     simulated networks, a check on the calibration; otherwise `NULL`.
#'
#' @examples
#' \donttest{
#' prior <- pow_net_prior(size ~ uniform(20, 30), mean_degree ~ uniform(3, 4),
#'                        node('gender') ~ bernoulli(p = 0.5))
#' spec  <- pow_spec(~ 0.8 * nodematch('gender'))
#' info  <- pow_information(prior, spec, n_setups = 10)
#' info
#' pow_calc(info, pow = c(0.8, 0.9))
#' }
#' @export
pow_information <- function(
    prior,
    spec,
    n_setups    = 40L,
    n_draws     = 25L,
    burnin      = 20000L,
    interval    = 1024L,
    calibration = NULL
) {
  stopifnot(inherits(prior, "pow_net_prior"), inherits(spec, "pow_spec"))
  stopifnot(n_setups >= 2L, n_draws >= 3L)

  theta <- NULL
  directed <- prior$directed
  ctl <- ergm::control.simulate.formula(
    MCMC.burnin = burnin,
    MCMC.interval = interval
  )

  # Checking if the calibration is compatible with the prior
  # and spec, and if not, stop with an error message.
  if (pow_is_calibrated(prior)) {

    # Check if there is a calibration, if not, run pow_calibrate to get one.
    if (is.null(calibration)) {
      calibration <- pow_calibrate(
        prior, spec, burnin = burnin, interval = interval
        )
    }

    # Check if the calibration is compatible with the prior and spec.
    if (!inherits(calibration, "pow_calibration") ||
        !identical(pow_sig(calibration$prior), pow_sig(prior)) ||
        !identical(pow_sig(calibration$spec), pow_sig(spec))) {
      stop(
        "`calibration` must come from pow_calibrate() with the same prior ",
        "and specification.", call. = FALSE
        )
    }
  } else if (!is.null(calibration)) {
    stop(
      "`calibration` applies only to a prior with `edges_logn`; this prior ",
      "conditions on each network's edge count.", call. = FALSE
      )
  }

  # In the conditional mode, the edge count is fixed, so the mean degree is
  # not reported. In the calibrated mode, the edge count is free, so the mean
  # degree is reported as a check on the calibration.
  c_deg <- if (directed) 1 else 2
  mean_degree <- numeric(0)

  setups <- list()
  failed <- 0L
  last_error <- NULL
  for (j in seq_len(n_setups)) {

    # The j-th sampled network: a size, an edge count and attributes.
    size <- pow_draw_sizes(prior, 1L)
    base <- pow_random_graph(
      size, pow_draw_edges(prior, size),
      directed = directed, attrs = pow_draw_attrs(prior, size)
      )

    # A term that does not fit these networks is the user's to fix, so it stops
    # here, with ergm's explanation, rather than counting as a failed sample.
    th <- pow_resolve_spec(spec, base)
    if (is.null(theta)) theta <- th
    if (!identical(names(th), names(theta))) pow_stop_levels(names(theta), names(th))

    # In the calibrated mode the edge count is free, set by the calibrated
    # edges coefficient adjusted for size, and edges becomes a statistic.
    edges <- if (!is.null(calibration)) {
      calibration$edges + calibration$edges_logn * log(size)
    }
    st <- tryCatch(
      pow_sim_stats(spec, base, theta, n_draws, ctl, edges = edges),
      error = function(e) { last_error <<- conditionMessage(e); NULL })
    if (is.null(st)) { failed <- failed + 1L; next }

    if (!is.null(edges)) {
      mean_degree <- c(mean_degree, mean(c_deg * st[, "edges"] / size))
    }
    setups[[length(setups) + 1L]] <- stats::cov(st)
  }

  if (length(setups) < 2L) {
    stop(
      "Simulation failed for ", failed, " of ", n_setups, " sampled networks, ",
      "leaving too few to estimate the information. Last error: ", last_error,
      call. = FALSE
      )
  }

  structure(list(
    info        = Reduce(`+`, setups) / length(setups),
    setups      = setups,
    theta       = theta,
    prior       = prior,
    spec        = spec,
    failed      = failed,
    calibration = calibration,
    mean_degree = if (length(mean_degree)) mean(mean_degree)
  ), class = "pow_information")
}

#' @export
print.pow_information <- function(x, ...) {
  cat("ergmpow information per network: ", length(x$setups),
      " sampled networks",
      if (x$failed) paste0(" (", x$failed, " failed)"), "\n", sep = "")
  if (!is.null(x$calibration)) {
    cat("  unconditional, edges = ", format(x$calibration$edges, digits = 4),
        " + ", format(x$calibration$edges_logn), " * log(n); mean degree ",
        format(x$mean_degree, digits = 4), " (target ",
        format(x$calibration$target), ")\n", sep = "")
  }
  print(x$info, digits = 4L)
  invisible(x)
}

#' Turn the first argument of pow_calc() / pow_curve() into information
#'
#' Accepts a `pow_information` object as is, or a design formula
#' `prior ~ effect sizes`, whose left-hand side is evaluated in the formula's
#' environment and whose right-hand side is parsed as in pow_spec().
#' @noRd
pow_as_information <- function(x, ...) {
  if (inherits(x, "pow_information")) {
    if (...length()) {
      warning("Simulation settings in `...` are ignored when `x` is already ",
              "a pow_information object.", call. = FALSE)
    }
    return(x)
  }
  if (!inherits(x, "formula") || length(x) != 3L) {
    stop("`x` must be a design formula such as ",
         "`net_desc ~ 2 * mutual + 1 * nodematch('gender')`, ",
         "or the result of pow_information().", call. = FALSE)
  }
  prior <- eval(x[[2L]], environment(x))
  if (!inherits(prior, "pow_net_prior")) {
    stop("The left-hand side of the design formula must be a prior from ",
         "pow_net_prior(); got an object of class `", class(prior)[1L], "`.",
         call. = FALSE)
  }
  spec <- pow_parse_spec(x[[3L]], env = environment(x))
  pow_information(prior, spec, ...)
}

#' Per-network variance of each coefficient's estimate
#'
#' The diagonal of the inverse information, so that the standard error with n
#' networks is sqrt(v / n). Using the full inverse rather than 1 / diag(info)
#' accounts for correlation between terms.
#' @noRd
pow_unit_variance <- function(info) {
  inv <- tryCatch(solve(info), error = function(e) NULL)
  if (is.null(inv)) {
    flat <- rownames(info)[diag(info) <= 0]
    stop("The information matrix is singular, so the effects cannot be ",
         "separated with any number of networks. ",
         if (length(flat)) paste0("Term(s) with no variance under this prior: ",
                                  paste0("`", flat, "`", collapse = ", "), ". "),
         "Check that the prior allows the statistics to vary, for instance that ",
         "a nodal attribute takes more than one value.", call. = FALSE)
  }
  setNames(diag(inv), rownames(info))
}

#' Power of each term's test
#'
#' The power curve: for each term in the specification, the probability that its
#' Wald test detects the effect, with the correct sign, in a study of \eqn{n}
#' networks. Computed in closed form from the information per network (see
#' [pow_information()]), so it is cheap to evaluate over many sample sizes.
#'
#' @section The formula:
#'
#' With \eqn{\bar I} the information per network, \eqn{n} networks give
#' \eqn{\mathrm{Var}(\hat\theta) \approx (n \bar I)^{-1}}, so the standard
#' error of coefficient \eqn{k} is
#'
#' \deqn{\mathrm{se}_k(n) = \sqrt{[\bar I^{-1}]_{kk} / n}.}
#'
#' The test rejects \eqn{H_0: \theta_k = 0} when
#' \eqn{|\hat\theta_k / \mathrm{se}_k| > z_{1-\alpha/2}}, and it counts as a
#' detection when the estimate also has the right sign. With
#' \eqn{\hat\theta_k} approximately normal around \eqn{\theta_k}, the power is
#'
#' \deqn{\mathrm{power}_k(n) = \Phi\!\left(\frac{|\theta_k|}{\mathrm{se}_k(n)} -
#'   z_{1-\alpha/2}\right).}
#'
#' A term with \eqn{\theta_k = 0} gets \eqn{\alpha}, the test's size. This is
#' the quantity [pow_empirical()] estimates by brute force, and the output has
#' the same `term`, `n` and `power` columns, so the two can be compared directly.
#'
#' The normal approximation is weakest when there are few networks: in the
#' package's calibration runs a nominal 5% test rejected a true null about 9% of
#' the time with 5 networks, and 5% with 15. Treat power for very small \eqn{n}
#' as optimistic.
#'
#' @param x A design formula `prior ~ effect sizes`, for example
#'   `net_desc ~ 2 * mutual + 1 * nodematch('gender')`, where `net_desc` comes
#'   from [pow_net_prior()] and the right-hand side follows the rules of
#'   [pow_spec()]. Alternatively, the result of [pow_information()].
#' @param n Numbers of networks (sample sizes) to evaluate the power at.
#' @param alpha Significance level of the tests.
#' @param ... Simulation settings passed to [pow_information()] when `x` is a
#'   formula (`n_setups`, `n_draws`, `burnin`, `interval`).
#'
#' @return A data frame with one row per statistic and sample size: `term`, `n`,
#'   `power`, and `se`, the standard error of the estimate at that sample size.
#'
#' @examples
#' \donttest{
#' net_desc <- pow_net_prior(size ~ uniform(20, 30), mean_degree ~ uniform(3, 4),
#'                           node('gender') ~ bernoulli(p = 0.5))
#' pow_curve(net_desc ~ 0.5 * nodematch('gender'), n = c(5, 10, 20),
#'           n_setups = 10)
#' }
#' @export
pow_curve <- function(x, n, alpha = 0.05, ...) {
  stopifnot(is.numeric(n), length(n) >= 1L, all(n > 0),
            is.numeric(alpha), length(alpha) == 1L, alpha > 0, alpha < 1)
  info <- pow_as_information(x, ...)
  v <- pow_unit_variance(info$info)
  theta <- info$theta
  z <- stats::qnorm(1 - alpha / 2)

  out <- do.call(rbind, lapply(names(theta), function(k) {
    se <- sqrt(v[[k]] / n)
    pw <- if (theta[[k]] == 0) rep(alpha, length(n)) else
      stats::pnorm(abs(theta[[k]]) / se - z)
    data.frame(term = k, n = n, power = pw, se = se, stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  out
}

#' Required number of networks for a target power
#'
#' For each term in the specification, the number of networks needed for its
#' Wald test to detect the effect with the target power. This is the question
#' the package exists to answer. The study as a whole needs the largest of these,
#' and the term that sets it is flagged as `binding`.
#'
#' @section The formula:
#'
#' Setting the power in [pow_curve()] equal to the target \eqn{p} and solving
#' for \eqn{n} gives
#'
#' \deqn{n^*_k = \frac{(z_{1-\alpha/2} + z_p)^2\, [\bar I^{-1}]_{kk}}
#'   {\theta_k^2},}
#'
#' where \eqn{\bar I} is the information per network ([pow_information()]).
#' The reported `n` is \eqn{n^*_k} rounded up to a whole number of networks. A
#' term with \eqn{\theta_k = 0} cannot be detected, and gets `Inf`.
#'
#' `edges` is never reported. In the conditional mode every network is
#' conditioned on its own edge count, so there is no `edges` coefficient; in the
#' calibrated mode it is a nuisance parameter calibrated to the mean degree, and
#' its estimation is accounted for in the other terms' standard errors.
#'
#' @section Monte Carlo error:
#'
#' \eqn{\bar I} is estimated by simulation, so \eqn{n^*_k} carries Monte Carlo
#' error. `n_mcse` is its jackknife standard error over the sampled networks of
#' [pow_information()] (`n_setups`, each one network's size, mean degree and
#' attributes drawn from the prior): recompute \eqn{n^*_k} leaving out each
#' sampled network in turn.
#' If it is large relative to `n`, increase `n_setups` (or `n_draws`).
#'
#' @section Small samples:
#'
#' The calculation relies on the normal approximation to the estimator, which is
#' weakest with few networks. When the required `n` is below about 15, treat it
#' as a lower bound and check it with [pow_empirical()].
#'
#' @inheritParams pow_curve
#' @param pow Target power(s), each strictly between 0 and 1.
#'
#' @return A data frame with one row per term and target power:
#'   \describe{
#'     \item{`term`}{The statistic, named as `ergm` names it (see [pow_terms]).}
#'     \item{`theta`}{The effect size.}
#'     \item{`power`}{The target power.}
#'     \item{`n`}{Required number of networks, rounded up.}
#'     \item{`n_mcse`}{Jackknife Monte Carlo standard error of the unrounded
#'       \eqn{n^*_k}.}
#'     \item{`binding`}{`TRUE` for the term that needs the most networks at
#'       that power, which is the one that sets the study's sample size.}
#'   }
#'   The `pow_information` object used is attached as attribute
#'   `"information"`, so it can be passed to [pow_curve()] without simulating
#'   again.
#'
#' @examples
#' \donttest{
#' net_desc <- pow_net_prior(size ~ uniform(20, 30), mean_degree ~ uniform(3, 4),
#'                           node('gender') ~ bernoulli(p = 0.5))
#' req <- pow_calc(net_desc ~ 0.5 * nodematch('gender') +
#'                   0.2 * gwesp(0.5, fixed = TRUE),
#'                 pow = c(0.8, 0.9), n_setups = 10)
#' req
#' # Reuse the simulation for the power curve:
#' pow_curve(attr(req, "information"), n = c(10, 20, 40))
#' }
#' @export
pow_calc <- function(x, pow = 0.8, alpha = 0.05, ...) {
  stopifnot(is.numeric(pow), length(pow) >= 1L, all(pow > 0 & pow < 1),
            is.numeric(alpha), length(alpha) == 1L, alpha > 0, alpha < 1)
  info <- pow_as_information(x, ...)
  theta <- info$theta
  keys <- names(theta)
  z <- stats::qnorm(1 - alpha / 2)

  n_star <- function(v, p) (z + stats::qnorm(p))^2 * v / theta^2
  # In the calibrated mode the information also covers the edges coefficient, a
  # nuisance: the full inverse accounts for it, and only the terms are kept.
  v <- pow_unit_variance(info$info)[keys]

  # Jackknife over the sampled networks: the information without sampled
  # network j is the average of the others.
  J <- length(info$setups)
  total <- info$info * J
  v_jack <- t(vapply(info$setups, function(Ij) {
    vj <- tryCatch(diag(solve((total - Ij) / (J - 1L)))[keys],
                   error = function(e) NULL)
    if (is.null(vj)) rep(NA_real_, length(keys)) else vj
  }, numeric(length(keys))))
  if (length(keys) == 1L) v_jack <- t(v_jack)

  out <- do.call(rbind, lapply(pow, function(p) {
    ns <- n_star(v, p)
    nj <- sweep(v_jack, 2L, (z + stats::qnorm(p))^2 / theta^2, "*")
    mcse <- apply(nj, 2L, function(col) {
      col <- col[is.finite(col)]
      if (length(col) < 2L) return(NA_real_)
      sqrt((length(col) - 1) / length(col) * sum((col - mean(col))^2))
    })
    n <- ifelse(is.finite(ns), ceiling(ns), Inf)
    data.frame(term = keys, theta = unname(theta), power = p, n = unname(n),
               n_mcse = unname(ifelse(is.finite(ns), mcse, NA_real_)),
               binding = seq_along(keys) == which.max(ns),
               stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  attr(out, "information") <- info
  out
}
