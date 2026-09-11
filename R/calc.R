# Generated using AI (Claude). Not yet reviewed by a human.

#' Required number of networks for a target power
#'
#' The user-facing calculator. Given a prior over the networks to be collected
#' and a set of effect sizes, returns the number of networks needed to detect
#' each effect at the requested power levels.
#'
#' @section Per-term answers:
#'
#' Power is a property of each coefficient, not of the model, so a required
#' sample size is reported per term along with which term is binding -- the one
#' that determines how many networks the study actually needs. In the example
#' below, `mutual` at an effect size of 2 and `nodematch` at 1 will not need the
#' same number of networks.
#'
#' `edges` is estimated as a baseline but never reported: it absorbs the density
#' of the observed networks and is essentially always significant, so a required
#' sample size for it would be both trivial and misleading.
#'
#' @param design A two-sided formula whose left-hand side is a `pow_net_prior`
#'   object and whose right-hand side gives effect sizes, as in
#'   `net_desc ~ 2 * mutual + 1 * nodematch('gender')`.
#' @param pow Target power levels.
#' @param model A `pow_model`, or `NULL` to load the one shipped with the
#'   package.
#' @param bank_size Networks drawn from the prior to characterise it.
#' @param seed Random seed for the network bank.
#'
#' @return A data frame with columns `term`, `effect_size`, `power`,
#'   `n_networks` and `binding`, and an attribute `"warnings"` listing any
#'   inputs outside the model's training range.
#'
#' @examples
#' \donttest{
#' # Needs a trained model; see `pow_train()` and `data-raw/`.
#' has_model <- nzchar(system.file("extdata", "model", "meta.rds",
#'                                 package = "ergmpow"))
#' if (pow_torch_available() && has_model) {
#'   net_desc <- pow_net_prior(
#'     size           ~ uniform(20, 100),
#'     density        ~ uniform(0.05, 0.2),
#'     node('gender') ~ bernoulli(p = 0.5),
#'     directed       = TRUE
#'   )
#'   pow_calc(net_desc ~ 2 * mutual + 1 * nodematch('gender'), pow = c(0.8, 0.9))
#' }
#' }
#' @export
pow_calc <- function(design, pow = c(0.8, 0.9), model = NULL,
                     bank_size = 8L, seed = 1L) {

  if (!inherits(design, "formula") || length(design) != 3L) {
    stop("`design` must be a two-sided formula, as in ",
         "`net_desc ~ 2 * mutual + 1 * nodematch('gender')`.", call. = FALSE)
  }
  if (any(pow <= 0 | pow >= 1)) {
    stop("`pow` must lie strictly between 0 and 1.", call. = FALSE)
  }

  prior <- eval(design[[2L]], envir = environment(design))
  if (!inherits(prior, "pow_net_prior")) {
    stop("The left-hand side of `design` must be a `pow_net_prior` object, ",
         "as returned by `pow_net_prior()`.", call. = FALSE)
  }

  spec <- pow_parse_spec(design[[3L]], directed = prior$directed)

  # Seeded before calibration, not just before the network bank: calibration
  # simulates networks of its own, so leaving it unseeded makes two calls with
  # the same arguments disagree.
  set.seed(seed)

  # `edges` is the baseline every other coefficient is relative to. When the
  # user has not supplied one -- and the README's example does not -- it is
  # derived from the density prior and then calibrated, since the other terms
  # shift the density away from plogis(theta_edges).
  if (!"edges" %in% names(spec$theta)) {
    d <- mean(c(prior$density$args$min %||% 0.1, prior$density$args$max %||% 0.1))
    spec$theta <- c(edges = stats::qlogis(min(max(d, 1e-3), 0.9)), spec$theta)
    spec <- pow_calibrate_edges(prior, spec)
  }

  model <- model %||% pow_load_model()
  pow_require_torch("Power calculation")

  if (!identical(model$dict_version, POW_DICT_VERSION)) {
    stop("The trained model was built against term dictionary v",
         model$dict_version, " but this version of ergmpow uses v",
         POW_DICT_VERSION, ". Retrain the model.", call. = FALSE)
  }

  nets <- suppressWarnings(pow_sim_networks(prior, spec, bank_size))
  probes <- pow_features(nets, attr_name = spec$attr)
  row <- pow_design_row(spec, attr(nets, "sizes"), attr(nets, "density"), probes)

  warn <- pow_check_support(row, spec, model)

  Tn <- nrow(POW_TERMS_DF); P <- length(model$targets)
  blank <- list(lo = array(0, c(1L, Tn, P)), hi = array(0, c(1L, Tn, P)),
                weight = array(0, c(1L, Tn, P)))
  batch <- pow_assemble(list(row), blank, model$targets, norm = model$norm)

  model$module$eval()
  out <- torch::with_no_grad(
    model$module(batch$term_idx, batch$term_val, batch$term_mask,
                 batch$design, batch$probes, batch$probe_mask)
  )
  mu <- as.array(out$mu)[1L, , ]        # (terms, targets), on the log(n) scale

  # Terms the user actually asked about: edges is a nuisance, and edges_logn is
  # only meaningful alongside it.
  reported <- setdiff(names(spec$theta), c("edges", "edges_logn"))
  if (!length(reported)) {
    stop("No reportable terms. Add at least one substantive term to the model.",
         call. = FALSE)
  }

  res <- do.call(rbind, lapply(reported, function(k) {
    ti <- match(k, POW_TERMS_DF$key)
    curve <- mu[ti, ]
    # The head emits the whole curve over `targets`; interpolate for the levels
    # the user asked for. Monotonicity is guaranteed by construction, so the
    # interpolation is always well defined.
    logn <- stats::approx(model$targets, curve, xout = pow, rule = 2)$y
    data.frame(term = k, effect_size = spec$theta[[k]], power = pow,
               n_networks = ceiling(exp(logn)), stringsAsFactors = FALSE)
  }))

  # The binding term at each power level is the one demanding the most networks.
  res$binding <- FALSE
  for (p in unique(res$power)) {
    idx <- which(res$power == p)
    res$binding[idx[which.max(res$n_networks[idx])]] <- TRUE
  }

  res <- res[order(res$power, -res$n_networks), , drop = FALSE]
  rownames(res) <- NULL
  attr(res, "warnings") <- warn
  if (length(warn)) {
    warning("This power calculation extrapolates beyond the training data:\n",
            paste0("  - ", warn, collapse = "\n"),
            "\nTreat the result as indicative.", call. = FALSE)
  }
  res
}

#' Flag inputs outside the model's training range
#'
#' Neural networks extrapolate without complaint. A power calculation quietly
#' produced from a region the model never saw is the failure mode most likely to
#' mislead, so it is reported rather than left implicit.
#'
#' @return A character vector of warnings, possibly empty.
#' @noRd
pow_check_support <- function(row, spec, model) {

  warn <- character(0)

  if (!is.null(model$norm$design_min)) {
    d <- row$design
    lo <- model$norm$design_min; hi <- model$norm$design_max
    for (j in seq_along(d)) {
      nm <- names(d)[j]
      if (d[j] < lo[j] || d[j] > hi[j]) {
        warn <- c(warn, sprintf(
          "%s = %.3g is outside the trained range [%.3g, %.3g].",
          nm, d[j], lo[j], hi[j]))
      }
    }
  }

  if (!is.null(model$theta_range)) {
    for (k in names(spec$theta)) {
      if (!k %in% colnames(model$theta_range)) next
      th <- spec$theta[[k]]
      lo <- model$theta_range["min", k]; hi <- model$theta_range["max", k]
      if (th < lo || th > hi) {
        warn <- c(warn, sprintf(
          "Effect size for `%s` (%.3g) is outside the trained range [%.3g, %.3g].",
          k, th, lo, hi))
      }
    }
  }

  warn
}

# Model persistence -----------------------------------------------------------

#' Save a trained power model
#'
#' @param model A `pow_model`.
#' @param dir Directory to write into.
#' @return The directory, invisibly.
#' @export
#' @examples
#' \donttest{
#' # Round-trips a model to disk; see `pow_train()` for how to fit one.
#' f <- system.file("extdata", "model", "meta.rds", package = "ergmpow")
#' if (pow_torch_available() && nzchar(f)) {
#'   pow_save_model(pow_load_model(), tempdir())
#' }
#' }
pow_save_model <- function(model, dir) {
  stopifnot(inherits(model, "pow_model"))
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  torch::torch_save(model$module, file.path(dir, "module.pt"))
  meta <- model[setdiff(names(model), "module")]
  saveRDS(meta, file.path(dir, "meta.rds"))
  invisible(dir)
}

#' Load a trained power model
#'
#' @param dir Directory to read from. Defaults to the model shipped with the
#'   package.
#' @return A `pow_model`.
#' @export
#' @examples
#' \donttest{
#' if (pow_torch_available()) {
#'   # Errors clearly when no model has been trained yet.
#'   try(pow_load_model())
#' }
#' }
pow_load_model <- function(dir = NULL) {
  pow_require_torch("Loading the power model")
  if (is.null(dir)) {
    dir <- system.file("extdata", "model", package = "ergmpow")
  }
  mp <- file.path(dir, "module.pt")
  mt <- file.path(dir, "meta.rds")
  if (!file.exists(mp) || !file.exists(mt)) {
    stop("No trained model found in '", dir, "'. Train one with `pow_train()` ",
         "and save it with `pow_save_model()`.", call. = FALSE)
  }
  meta <- readRDS(mt)
  structure(c(list(module = torch::torch_load(mp)), meta), class = "pow_model")
}
