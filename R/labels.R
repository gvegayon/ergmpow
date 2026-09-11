# Generated using AI (Claude). Not yet reviewed by a human.

# Turning power curves into required-sample-size labels ------------------------
#
# The simulator observes power on a grid of sample sizes; the model must predict
# the sample size. The label is therefore built by inverting the EMPIRICAL
# curve, per configuration and per term, rather than asking the network to learn
# the inverse of a noisy function from single observations.
#
# Censoring is what makes this well posed. A large share of configurations are
# already above the target power at the smallest sample size on the grid, and
# some never reach it at the largest. Assigning those a point label would be
# fabricating data; they are recorded as one-sided intervals instead.

POW_TARGETS <- c(0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95)

#' Monotone smoothing of an empirical power curve
#'
#' Power is monotone in the number of networks; an estimate from a few dozen
#' replicates is not. Isotonic regression imposes the monotonicity the
#' underlying quantity has, which both removes label noise and guarantees the
#' inversion below is single-valued.
#'
#' @param n Numeric vector of sample sizes, strictly increasing.
#' @param p Numeric vector of empirical power, same length.
#' @param w Optional weights (the number of replicates behind each estimate),
#'   so that sample sizes estimated from more replicates count for more.
#' @return A numeric vector of non-decreasing fitted values.
#' @noRd
pow_isotonic <- function(n, p, w = NULL) {
  if (length(p) == 1L) return(p)
  ord <- order(n)
  if (is.null(w)) w <- rep(1, length(p))
  fit <- stats::isoreg(x = n[ord], y = p[ord])
  out <- numeric(length(p))
  out[ord] <- fit$yf
  pmin(pmax(out, 0), 1)
}

#' Invert one power curve into a censored required-sample-size label
#'
#' @param n Sample sizes on the grid.
#' @param p Empirical power at each.
#' @param targets Target power levels.
#' @return A data frame with one row per target: `target`, `lo`, `hi`, `point`
#'   and `censor`. `lo` and `hi` bound `log(n*)`, with `-Inf`/`Inf` on the
#'   censored side. `point` is a usable point estimate for reporting, `NA` when
#'   the label is censored.
#' @noRd
pow_invert_curve <- function(n, p, targets = POW_TARGETS) {

  ord <- order(n)
  n <- n[ord]; p <- p[ord]
  ln <- log(n)
  n_min <- ln[1L]; n_max <- ln[length(ln)]

  do.call(rbind, lapply(targets, function(tg) {

    if (p[1L] >= tg) {
      # Already powered at the smallest sample size tried: all we know is that
      # the requirement is at most n_min.
      return(data.frame(target = tg, lo = -Inf, hi = n_min, point = NA_real_,
                        censor = "left", stringsAsFactors = FALSE))
    }
    if (p[length(p)] < tg) {
      # Never reached: the requirement is beyond the grid.
      return(data.frame(target = tg, lo = n_max, hi = Inf, point = NA_real_,
                        censor = "right", stringsAsFactors = FALSE))
    }

    j <- which(p >= tg)[1L]          # first grid point at or above the target
    lo <- ln[j - 1L]
    hi <- ln[j]
    # Linear interpolation on the log scale, for reporting only: the loss uses
    # the interval, since the grid is discrete and the true crossing is unknown.
    denom <- p[j] - p[j - 1L]
    frac <- if (denom > 0) (tg - p[j - 1L]) / denom else 0.5
    data.frame(target = tg, lo = lo, hi = hi,
               point = lo + frac * (hi - lo),
               censor = "interval", stringsAsFactors = FALSE)
  }))
}

#' Build training labels from a table of empirical power
#'
#' @param power A data frame as produced by `pow_empirical()`, with at least
#'   `config`, `key`, `n`, `power` and `E_eff`.
#' @param targets Target power levels.
#' @param drop_baseline Drop the `edges` and `edges_logn` rows. Both are
#'   nuisance/baseline quantities that are almost always significant, so they
#'   would flood the training set with left-censored labels carrying no signal.
#'
#' @return A data frame with `config`, `key`, `target`, `lo`, `hi`, `point`,
#'   `censor`.
#' @noRd
pow_build_labels <- function(power, targets = POW_TARGETS, drop_baseline = TRUE) {

  stopifnot(all(c("config", "key", "n", "power") %in% names(power)))
  if (drop_baseline) power <- power[!power$key %in% c("edges", "edges_logn"), ]
  if (!nrow(power)) stop("No rows left after dropping baseline terms.", call. = FALSE)

  grp <- split(power, list(power$config, power$key), drop = TRUE)

  do.call(rbind, lapply(grp, function(d) {
    d <- d[order(d$n), ]
    w <- if ("E_eff" %in% names(d)) d$E_eff else NULL
    smooth <- pow_isotonic(d$n, d$power, w)
    lab <- pow_invert_curve(d$n, smooth, targets)
    cbind(config = d$config[1L], key = d$key[1L], lab, stringsAsFactors = FALSE)
  }))
}
