# Generated using AI (Claude). Not yet reviewed by a human.

# Neural architecture ---------------------------------------------------------
#
# The mapping is the one the README specifies:
#
#   {graph embedding, sufficient-statistic embedding, theta, d, power} -> n
#
# with one departure in how power enters. Rather than taking a target power as
# an input feature and emitting a single number, the head emits the whole
# required-sample-size curve over a fixed grid of power levels in one pass, as
# cumulative positive increments. That is equivalent, but it makes n*(p)
# non-decreasing in p BY CONSTRUCTION rather than by hoping the network learns
# it, and one forward pass answers every power level at once.

#' Encode a set of networks, permutation-invariantly
#'
#' A DeepSets encoder: an MLP per network, then mean and max pooling across the
#' sample, then a second MLP. Pooling is what makes it permutation invariant,
#' which matters because a sample of networks has no meaningful order.
#'
#' Mean and max are both kept because they answer different questions: mean
#' describes the typical network in the sample, max detects whether any single
#' network dominates it.
#'
#' @noRd
pow_set_encoder <- torch::nn_module(
  "pow_set_encoder",
  initialize = function(n_probes, d_model) {
    self$phi <- torch::nn_sequential(
      torch::nn_linear(n_probes, d_model), torch::nn_gelu(),
      torch::nn_linear(d_model, d_model), torch::nn_gelu()
    )
    self$rho <- torch::nn_sequential(
      torch::nn_linear(2 * d_model, d_model), torch::nn_gelu(),
      torch::nn_linear(d_model, d_model)
    )
  },
  # probes: (batch, n_nets, n_probes); mask: (batch, n_nets), 1 for real entries
  forward = function(probes, mask) {
    h <- self$phi(probes)                              # (b, k, d)
    m <- mask$unsqueeze(-1)                            # (b, k, 1)
    denom <- m$sum(dim = 2)$clamp(min = 1)
    mean_pool <- (h * m)$sum(dim = 2) / denom
    # Padding must not win the max, so masked positions are pushed very low.
    max_pool <- (h + (m - 1) * 1e4)$max(dim = 2)[[1]]
    self$rho(torch::torch_cat(list(mean_pool, max_pool), dim = 2))
  }
)

#' The ergmpow power model
#'
#' Tokens are assembled and passed through a small transformer encoder:
#'
#' * one token per **model term** present in the specification, combining a
#'   learned per-term embedding with its effect size;
#' * one **design** token carrying the size distribution, density and
#'   directedness;
#' * one **graph** token from the set encoder over the network bank;
#' * a learned **CLS** token.
#'
#' Attention over term tokens is what lets one trained model serve arbitrary
#' specifications: a term that is absent is masked out rather than requiring a
#' differently-shaped network.
#'
#' The head is per-term, because power is per-coefficient.
#'
#' @noRd
pow_net_module <- torch::nn_module(
  "pow_net_module",
  initialize = function(n_terms, n_probes, n_design, n_targets,
                        d_model = 64L, n_heads = 4L, n_layers = 2L,
                        dropout = 0.1) {

    self$n_terms <- n_terms
    self$n_targets <- n_targets
    self$d_model <- d_model

    self$term_emb <- torch::nn_embedding(n_terms, d_model)
    # Effect size enters as value, sign and log-magnitude: power depends on the
    # magnitude far more than the raw value, and sign matters for direction.
    self$term_val <- torch::nn_linear(3L, d_model)

    self$design_enc <- torch::nn_sequential(
      torch::nn_linear(n_design, d_model), torch::nn_gelu(),
      torch::nn_linear(d_model, d_model)
    )
    self$set_enc <- pow_set_encoder(n_probes, d_model)

    self$cls <- torch::nn_parameter(torch::torch_randn(1L, 1L, d_model) * 0.02)
    self$norm <- torch::nn_layer_norm(d_model)

    layer <- torch::nn_transformer_encoder_layer(
      d_model = d_model, nhead = n_heads, dim_feedforward = 4L * d_model,
      dropout = dropout, activation = "gelu", batch_first = TRUE
    )
    self$encoder <- torch::nn_transformer_encoder(layer, num_layers = n_layers)

    # Monotone-in-power head: a base level plus positive increments.
    self$head_base <- torch::nn_linear(d_model, 1L)
    self$head_inc <- torch::nn_linear(d_model, n_targets - 1L)
    self$head_logsd <- torch::nn_linear(d_model, 1L)
  },

  # term_idx  : (b, T) integer term ids
  # term_val  : (b, T, 3)
  # term_mask : (b, T) 1 where the term is present
  # design    : (b, n_design)
  # probes    : (b, K, n_probes); probe_mask: (b, K)
  forward = function(term_idx, term_val, term_mask, design, probes, probe_mask) {

    b <- term_idx$size(1L)

    tok_terms <- self$term_emb(term_idx) + self$term_val(term_val)   # (b, T, d)
    tok_design <- self$design_enc(design)$unsqueeze(2L)              # (b, 1, d)
    tok_graph <- self$set_enc(probes, probe_mask)$unsqueeze(2L)      # (b, 1, d)
    tok_cls <- self$cls$expand(c(b, 1L, self$d_model))

    x <- torch::torch_cat(list(tok_cls, tok_design, tok_graph, tok_terms), dim = 2L)
    x <- self$norm(x)

    # CLS, design and graph tokens are always visible; term tokens only when
    # present. The mask marks positions to IGNORE.
    always <- torch::torch_zeros(c(b, 3L), dtype = torch::torch_bool(),
                                device = term_mask$device)
    pad <- torch::torch_cat(list(always, term_mask < 0.5), dim = 2L)

    h <- self$encoder(x, src_key_padding_mask = pad)
    h_terms <- h[, 4:(3L + self$n_terms), ]                          # (b, T, d)

    base <- self$head_base(h_terms)                                  # (b, T, 1)
    inc <- torch::nnf_softplus(self$head_inc(h_terms))               # (b, T, P-1)
    # Cumulative sum of positive increments: n*(p) cannot decrease as p rises.
    mu <- torch::torch_cat(list(base, base + inc$cumsum(dim = 3L)), dim = 3L)

    log_sd <- self$head_logsd(h_terms)$clamp(min = -3, max = 3)
    list(mu = mu, log_sd = log_sd$expand_as(mu))
  }
)

# Loss ------------------------------------------------------------------------

#' Standard normal CDF, differentiably
#' @noRd
pow_std_normal_cdf <- function(z) {
  0.5 * (1 + torch::torch_erf(z / sqrt(2)))
}

#' Interval-censored Gaussian negative log-likelihood
#'
#' Every label is an interval on `log(n*)`. Configurations already powered at
#' the smallest sample size tried are left-censored (`lo = -Inf`); those never
#' reaching the target by the largest are right-censored (`hi = Inf`); the rest
#' are bracketed by adjacent grid points.
#'
#' Using the interval rather than a point label is what makes the direct
#' `-> n` mapping learnable. A large share of configurations are saturated at
#' small sample sizes, and assigning them an invented point label would teach
#' the model a number the data never contained.
#'
#' @param mu,log_sd Predicted location and log scale.
#' @param lo,hi Interval bounds, possibly infinite.
#' @param weight Per-observation weight (0 masks an entry out).
#' @return A scalar loss tensor.
#' @noRd
pow_censored_nll <- function(mu, log_sd, lo, hi, weight) {

  sd <- torch::torch_exp(log_sd)

  # Infinities are replaced by finite sentinels before the subtraction, since
  # Inf - Inf would produce NaN gradients even where the term is unused.
  lo_inf <- torch::torch_isinf(lo)
  hi_inf <- torch::torch_isinf(hi)
  lo_s <- torch::torch_where(lo_inf, torch::torch_zeros_like(lo), lo)
  hi_s <- torch::torch_where(hi_inf, torch::torch_zeros_like(hi), hi)

  p_lo <- torch::torch_where(lo_inf, torch::torch_zeros_like(mu),
                             pow_std_normal_cdf((lo_s - mu) / sd))
  p_hi <- torch::torch_where(hi_inf, torch::torch_ones_like(mu),
                             pow_std_normal_cdf((hi_s - mu) / sd))

  prob <- (p_hi - p_lo)$clamp(min = 1e-6)
  nll <- -torch::torch_log(prob) * weight
  nll$sum() / weight$sum()$clamp(min = 1)
}
