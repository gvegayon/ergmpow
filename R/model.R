# Generated using AI (Claude). Not yet reviewed by a human.

# Surrogate model -------------------------------------------------------------
#
# pow_empirical() answers "what is the power at n networks?" by brute force, one
# ERGM fit at a time. The surrogate learns that answer from a bank of such
# simulations, so that a new question costs a matrix product instead of hours.
#
# What it learns is the power curve: for a network prior, a specification and a
# number of networks n, the power of each term's test. The required sample size
# is read off the curve afterwards (pow_calc()).
#
# This first version summarises the prior with a handful of numbers and feeds a
# multilayer perceptron. It does not (yet) use the graph or sufficient-statistic
# embeddings described in the README. Only training needs libtorch: the fitted
# network is stored as plain R arrays and prediction is base R.

#' Run a function under a fixed seed, leaving the caller's RNG untouched
#' @noRd
pow_with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv())
  on.exit({
    if (had) assign(".Random.seed", old, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv())
  })
  set.seed(seed)
  expr
}

# Feature construction --------------------------------------------------------

# A function, not a constant: files are sourced alphabetically, so the term
# dictionary in spec.R does not exist yet when this file is read.
pow_feature_names <- function() {
  c("directed",
    paste0("present_", POW_TERMS_DF$key),
    paste0("theta_", POW_TERMS_DF$key),
    "log_mean_size", "cv_size", "log_mean_density", "sd_density",
    "match_prob", "log_n")
}

#' Describe a prior, a specification and a sample size as a feature vector
#'
#' The prior is summarised from a fixed set of draws, so the same prior always
#' gives the same features and the caller's random number stream is untouched.
#'
#' @param prior A `pow_net_prior`.
#' @param spec A `pow_spec`.
#' @param n Numeric vector of numbers of networks.
#' @return A matrix with one row per element of `n` and one column per entry of
#'   `pow_feature_names()`.
#' @noRd
pow_features <- function(prior, spec, n) {
  enc <- pow_encode_spec(spec)
  summ <- pow_with_seed(1L, {
    size <- pow_draw_sizes(prior, 500L)
    dens <- pow_draw_density(prior, 500L)
    a <- pow_draw_attrs(prior, 500L)
    c(log_mean_size = log(mean(size)),
      cv_size = stats::sd(size) / mean(size),
      log_mean_density = log(mean(dens)),
      sd_density = stats::sd(dens),
      # Chance that two nodes drawn at random agree on the first attribute: the
      # baseline against which a nodematch effect is measured.
      match_prob = if (length(a)) sum(prop.table(table(a[[1L]]))^2) else 0)
  })
  base <- c(directed = as.numeric(spec$directed),
            setNames(enc[, "present"], paste0("present_", rownames(enc))),
            setNames(enc[, "theta"], paste0("theta_", rownames(enc))),
            summ)
  x <- matrix(rep(base, each = length(n)), nrow = length(n),
              dimnames = list(NULL, names(base)))
  x <- cbind(x, log_n = log(n))
  x[, pow_feature_names(), drop = FALSE]
}

# Training data ---------------------------------------------------------------

#' Simulate the training data for the power model
#'
#' Runs [pow_empirical()] on every configuration of a training design and
#' collects the results. This is the expensive step: it performs
#' `n_configs * E * length(n_grid)` ERGM fits (see [pow_preset()] for budgets),
#' so it is separate from [pow_train()], and its result can be saved with
#' [saveRDS()] and reused. Fits are cached on disk by [pow_empirical()], so an
#' interrupted run resumes where it stopped.
#'
#' A configuration for which every fit fails (see [pow_empirical()]) is dropped,
#' and its identifier and the reason are kept in the `"failed"` attribute.
#'
#' @param design A list of configurations from [pow_training_design()]. Its
#'   `"E"` and `"n_grid"` attributes say how many replicates to run and at which
#'   numbers of networks.
#' @param ... Further arguments passed to [pow_empirical()], for instance
#'   `cl`, `cache_dir`, `timeout` or `control`.
#' @param verbose Print progress, one line per configuration.
#'
#' @return An object of class `pow_training_data`: a list with
#'   * `design`: the configurations that produced data;
#'   * `power`: a data frame with one row per configuration, term and sample
#'     size: `config`, `key`, `n`, `power`, `E_eff` (replicates that converged),
#'     as returned by [pow_empirical()].
#'
#' @examples
#' \donttest{
#' design <- pow_training_design(list(n_configs = 3L, E = 3L, n_grid = c(4L, 10L)),
#'                               seed = 1)
#' td <- pow_training_data(design, cache_dir = NULL)
#' head(td$power)
#' }
#' @export
pow_training_data <- function(design, ..., verbose = TRUE) {
  stopifnot(is.list(design), length(design) >= 1L)
  E <- attr(design, "E"); n_grid <- attr(design, "n_grid")
  if (is.null(E) || is.null(n_grid)) {
    stop("`design` must come from pow_training_design() (it has no 'E' or 'n_grid').",
         call. = FALSE)
  }

  rows <- list(); kept <- list(); failed <- list()
  for (cfg in design) {
    if (verbose) message("pow_training_data(): configuration ", cfg$id, " of ", length(design))
    res <- tryCatch(
      pow_empirical(cfg$prior, cfg$spec, n_grid = n_grid, E = E, ...),
      error = function(e) conditionMessage(e)
    )
    if (is.character(res)) {
      failed[[as.character(cfg$id)]] <- res
      next
    }
    kept[[length(kept) + 1L]] <- cfg
    rows[[length(rows) + 1L]] <- data.frame(
      config = cfg$id, key = res$key, n = res$n, power = res$power,
      E_eff = res$E_eff, stringsAsFactors = FALSE)
  }
  if (!length(rows)) {
    stop("Every configuration failed. First reason: ", failed[[1L]], call. = FALSE)
  }
  structure(list(design = kept, power = do.call(rbind, rows)),
            failed = failed, class = "pow_training_data")
}

#' @export
print.pow_training_data <- function(x, ...) {
  cat("ergmpow training data: ", length(x$design), " configurations, ",
      nrow(x$power), " (term, n) power estimates\n", sep = "")
  f <- attr(x, "failed")
  if (length(f)) cat(length(f), " configuration(s) failed and were dropped\n", sep = "")
  invisible(x)
}

# Training ---------------------------------------------------------------------

#' Turn training data into the matrices the network is trained on
#'
#' One row per (configuration, sample size). The target is the empirical power of
#' each dictionary slot; `mask` is 1 where the configuration has that term and
#' the estimate exists, and `weight` is the number of replicates behind it.
#' @noRd
pow_design_matrices <- function(data) {
  keys <- POW_TERMS_DF$key
  X <- list(); Y <- list(); M <- list(); W <- list(); G <- list()
  by_cfg <- split(data$power, data$power$config)
  for (cfg in data$design) {
    p <- by_cfg[[as.character(cfg$id)]]
    for (n in sort(unique(p$n))) {
      pn <- p[p$n == n, ]
      y <- m <- w <- numeric(length(keys))
      i <- match(pn$key, keys)
      y[i] <- pn$power; m[i] <- 1; w[i] <- pn$E_eff
      X[[length(X) + 1L]] <- pow_features(cfg$prior, cfg$spec, n)
      Y[[length(Y) + 1L]] <- y; M[[length(M) + 1L]] <- m; W[[length(W) + 1L]] <- w
      G[[length(G) + 1L]] <- cfg$id
    }
  }
  list(x = do.call(rbind, X), y = do.call(rbind, Y), mask = do.call(rbind, M),
       weight = do.call(rbind, W), config = unlist(G),
       n_range = range(data$power$n))
}

#' Train the power model
#'
#' Fits a small multilayer perceptron that maps a network prior, a model
#' specification and a number of networks \eqn{n} to the power of the test of each
#' term. Requires libtorch ([pow_torch_available()]); the result does not, and
#' [pow_predict()] and [pow_calc()] run in base R.
#'
#' @section The model:
#'
#' Let \eqn{x} be the feature vector for a configuration at \eqn{n} networks: the
#' directedness; for each of the dictionary's six terms whether it is present and
#' its effect size \eqn{\theta_k}, both zero when absent (the padding step); a
#' summary of the prior (log mean size, coefficient of variation of size, log
#' mean density, standard deviation of density, and the chance that two nodes
#' agree on the first attribute); and \eqn{\log n}. After centring and scaling,
#'
#' \deqn{\hat p(x) = \sigma\!\left(W_3\, \mathrm{relu}\!\left(W_2\,
#'   \mathrm{relu}(W_1 x + b_1) + b_2\right) + b_3\right) \in (0, 1)^6,}
#'
#' one output per term. Only the terms a configuration contains are scored. With
#' \eqn{p_{k}} the empirical power of term \eqn{k} from \eqn{E_{k}} converged
#' replicates and \eqn{m_k \in \{0,1\}} marking a term as present, the loss is the
#' replicate-weighted binary cross-entropy
#'
#' \deqn{\mathcal{L} = -\frac{\sum_k m_k E_k \left[p_k \log \hat p_k + (1 - p_k)
#'   \log(1 - \hat p_k)\right]}{\sum_k m_k E_k},}
#'
#' averaged over rows, which treats a power estimate as a proportion and so
#' trusts estimates from more replicates more. It is minimised with Adam.
#'
#' @section Validation:
#'
#' A fraction `validation` of the *configurations* (not rows) is held out, so the
#' validation loss measures generalisation to specifications and priors the
#' model has not seen. It is reported per epoch in the `"history"` of the result.
#' No hold-out is made when there are fewer than five configurations.
#'
#' @param data A `pow_training_data` object from [pow_training_data()].
#' @param hidden Width of the two hidden layers.
#' @param epochs Number of passes over the data (full batch).
#' @param lr Adam learning rate.
#' @param validation Fraction of configurations held out for validation.
#' @param seed Seed for the hold-out split and the weight initialisation.
#' @param verbose Print the losses every 100 epochs.
#'
#' @return An object of class `pow_model`, for [pow_predict()] and [pow_calc()].
#'   It is plain R data, so it can be saved with [saveRDS()].
#'
#' @examples
#' \donttest{
#' if (pow_torch_available()) {
#'   design <- pow_training_design(list(n_configs = 3L, E = 3L, n_grid = c(4L, 10L)),
#'                                 seed = 1)
#'   td <- pow_training_data(design, cache_dir = NULL)
#'   model <- pow_train(td, epochs = 100)
#'   model
#' }
#' }
#' @export
pow_train <- function(data, hidden = 64L, epochs = 500L, lr = 0.01,
                      validation = 0.2, seed = 1L, verbose = FALSE) {
  stopifnot(inherits(data, "pow_training_data"))
  pow_require_torch("pow_train()")
  mats <- pow_design_matrices(data)

  cfgs <- unique(mats$config)
  set.seed(seed)
  val_cfg <- if (length(cfgs) >= 5L) sample(cfgs, max(1L, round(validation * length(cfgs)))) else NULL
  is_val <- mats$config %in% val_cfg

  center <- colMeans(mats$x[!is_val, , drop = FALSE])
  scale <- apply(mats$x[!is_val, , drop = FALSE], 2L, stats::sd)
  scale[!is.finite(scale) | scale < 1e-8] <- 1
  tt <- function(m) torch::torch_tensor(m, dtype = torch::torch_float())
  prep <- function(idx) list(
    x = tt(sweep(sweep(mats$x[idx, , drop = FALSE], 2L, center), 2L, scale, "/")),
    y = tt(mats$y[idx, , drop = FALSE]),
    w = tt(mats$mask[idx, , drop = FALSE] * mats$weight[idx, , drop = FALSE]))
  tr <- prep(!is_val)
  va <- if (any(is_val)) prep(is_val) else NULL

  loss_fn <- function(net, d) {
    ce <- torch::nnf_binary_cross_entropy_with_logits(net(d$x), d$y, reduction = "none")
    (ce * d$w)$sum() / d$w$sum()$clamp(min = 1e-8)
  }

  torch::torch_manual_seed(seed)
  hidden <- as.integer(hidden)
  net <- torch::nn_sequential(
    torch::nn_linear(length(pow_feature_names()), hidden), torch::nn_relu(),
    torch::nn_linear(hidden, hidden), torch::nn_relu(),
    torch::nn_linear(hidden, nrow(POW_TERMS_DF)))
  opt <- torch::optim_adam(net$parameters, lr = lr)

  history <- data.frame(epoch = seq_len(epochs), train = NA_real_, validation = NA_real_)
  for (e in seq_len(epochs)) {
    net$train()
    opt$zero_grad()
    l <- loss_fn(net, tr)
    l$backward()
    opt$step()
    history$train[e] <- l$item()
    if (!is.null(va)) {
      net$eval()
      history$validation[e] <- torch::with_no_grad(loss_fn(net, va))$item()
    }
    if (verbose && e %% 100L == 0L) {
      message(sprintf("epoch %d: train %.4f%s", e, history$train[e],
                      if (is.null(va)) "" else sprintf(", validation %.4f", history$validation[e])))
    }
  }

  # Plain arrays, so the model survives saveRDS() and needs no libtorch to use.
  p <- lapply(net$parameters, torch::as_array)
  structure(list(
    weights = list(W1 = p[[1L]], b1 = p[[2L]], W2 = p[[3L]], b2 = p[[4L]],
                   W3 = p[[5L]], b3 = p[[6L]]),
    center = center, scale = scale,
    n_range = mats$n_range, dict_version = POW_DICT_VERSION,
    n_configs = length(cfgs), validation_configs = val_cfg,
    history = history
  ), class = "pow_model")
}

#' @export
print.pow_model <- function(x, ...) {
  h <- x$history
  cat("ergmpow power model: ", x$n_configs, " training configurations, ",
      "n in [", x$n_range[1L], ", ", x$n_range[2L], "]\n", sep = "")
  cat(sprintf("final loss: train %.4f", h$train[nrow(h)]))
  if (!all(is.na(h$validation))) cat(sprintf(", validation %.4f", h$validation[nrow(h)]))
  cat("\n")
  invisible(x)
}

# Prediction -------------------------------------------------------------------

#' Run the stored network on a feature matrix, in base R
#' @noRd
pow_forward <- function(model, x) {
  w <- model$weights
  x <- sweep(sweep(x, 2L, model$center), 2L, model$scale, "/")
  layer <- function(h, W, b) sweep(h %*% t(W), 2L, b, "+")
  h <- pmax(layer(x, w$W1, w$b1), 0)
  h <- pmax(layer(h, w$W2, w$b2), 0)
  stats::plogis(layer(h, w$W3, w$b3))
}

#' Predict the power of each term
#'
#' Evaluates a trained [pow_train()] model: for a network prior, a specification
#' and one or more numbers of networks, the predicted probability that the test of
#' each term in the specification rejects. It runs in base R and takes a fraction
#' of a second, in place of the hours [pow_empirical()] would need.
#'
#' Predictions are only trustworthy within the region the model was trained on. A
#' warning is given for sample sizes outside the range of the training grid, and
#' the model should be checked against [pow_empirical()] for the kind of problem
#' at hand before it is relied on.
#'
#' @param model A `pow_model` from [pow_train()].
#' @param prior A `pow_net_prior`.
#' @param spec A `pow_spec`.
#' @param n Numbers of networks (sample sizes) to predict at.
#'
#' @return A data frame with one row per term and sample size: `key`, `n` and
#'   `power`, in the shape of [pow_empirical()]'s output.
#'
#' @examples
#' \donttest{
#' if (pow_torch_available()) {
#'   design <- pow_training_design(list(n_configs = 3L, E = 3L, n_grid = c(4L, 10L)),
#'                                 seed = 1)
#'   model <- pow_train(pow_training_data(design, cache_dir = NULL), epochs = 100)
#'   prior <- pow_net_prior(size ~ uniform(20, 30), density ~ uniform(0.1, 0.15),
#'                          node('gender') ~ bernoulli(p = 0.5))
#'   spec  <- pow_spec(~ 0.8 * nodematch('gender'), directed = FALSE)
#'   pow_predict(model, prior, spec, n = c(5, 10))
#' }
#' }
#' @export
pow_predict <- function(model, prior, spec, n) {
  stopifnot(inherits(model, "pow_model"), inherits(prior, "pow_net_prior"),
            inherits(spec, "pow_spec"), is.numeric(n), length(n) >= 1L, all(n >= 1))
  if (!identical(model$dict_version, POW_DICT_VERSION)) {
    stop("This model was trained against term dictionary version ",
         model$dict_version, ", but this package uses version ", POW_DICT_VERSION,
         ". Retrain it with pow_train().", call. = FALSE)
  }
  pow_check_directed(prior, spec)
  if (any(n < model$n_range[1L] | n > model$n_range[2L])) {
    warning("`n` is outside the range the model was trained on (",
            model$n_range[1L], " to ", model$n_range[2L],
            "); the prediction is an extrapolation.", call. = FALSE)
  }
  p <- pow_forward(model, pow_features(prior, spec, n))
  keys <- names(spec$theta)
  out <- do.call(rbind, lapply(keys, function(k) {
    data.frame(key = k, n = n, power = p[, match(k, POW_TERMS_DF$key)],
               stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  out
}

#' Required number of networks for a target power
#'
#' For each term in a specification, the smallest number of networks at which the
#' model predicts at least the target power. This is the question the package
#' exists to answer.
#'
#' The search is over whole numbers of networks from 1 to `n_max`, which by
#' default is the largest sample size in the model's training grid: the model is
#' not asked to extrapolate. A term whose predicted power does not reach the
#' target within that range gets `NA`, which means "not achievable with the
#' sample sizes the model knows about", not "impossible". A term with an effect
#' of zero has no power beyond the test's size, so it should come back `NA`.
#'
#' @param model A `pow_model` from [pow_train()].
#' @param prior A `pow_net_prior`.
#' @param spec A `pow_spec`.
#' @param power Target power, between 0 and 1.
#' @param n_max Largest number of networks to consider. Defaults to the largest
#'   in the training grid.
#'
#' @return A data frame with one row per term: `key`, `power` (the target) and
#'   `n` (the required number of networks, or `NA`).
#'
#' @examples
#' \donttest{
#' if (pow_torch_available()) {
#'   design <- pow_training_design(list(n_configs = 3L, E = 3L, n_grid = c(4L, 10L)),
#'                                 seed = 1)
#'   model <- pow_train(pow_training_data(design, cache_dir = NULL), epochs = 100)
#'   prior <- pow_net_prior(size ~ uniform(20, 30), density ~ uniform(0.1, 0.15),
#'                          node('gender') ~ bernoulli(p = 0.5))
#'   spec  <- pow_spec(~ 0.8 * nodematch('gender'), directed = FALSE)
#'   pow_calc(model, prior, spec, power = 0.8)
#' }
#' }
#' @export
pow_calc <- function(model, prior, spec, power = 0.8, n_max = NULL) {
  stopifnot(is.numeric(power), length(power) == 1L, power > 0, power < 1)
  if (is.null(n_max)) n_max <- model$n_range[2L]
  grid <- seq.int(model$n_range[1L], as.integer(n_max))
  curve <- pow_predict(model, prior, spec, grid)
  out <- do.call(rbind, lapply(split(curve, curve$key), function(d) {
    hit <- d$n[d$power >= power]
    data.frame(key = d$key[1L], power = power,
               n = if (length(hit)) min(hit) else NA_integer_,
               stringsAsFactors = FALSE)
  }))
  out <- out[match(names(spec$theta), out$key), , drop = FALSE]
  rownames(out) <- NULL
  out
}
