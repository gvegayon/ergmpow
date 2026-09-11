# Generated using AI (Claude). Not yet reviewed by a human.

# Per-network probes ----------------------------------------------------------
#
# Each network is reduced to a fixed-width vector of structural descriptors.
# These serve both branches of the architecture at once: they are the
# "sufficient statistics" the README describes, and they are the per-network
# representation the set encoder pools over.
#
# They are computed from the adjacency matrix in base R rather than through
# ergm::summary(). Two reasons. Directed and undirected networks expose
# different ergm terms (`kstar` is undirected-only, `istar`/`ostar` directed-
# only), which would give the two regimes different feature widths and prevent
# one trained model from covering both. And repeated summary() calls over tens
# of thousands of networks are far slower than a few matrix products on
# matrices this size.

POW_PROBE_NAMES <- c(
  "n", "log_n", "density",
  "deg_mean", "deg_sd", "deg_cv", "deg_max_rel", "frac_isolates",
  "twostar_rel", "threestar_rel",
  "triangle_rel", "transitivity",
  "deg_assort",
  "esp_mean", "esp_sd", "dsp_mean", "frac_dyads_shared",
  "homophily_obs", "homophily_excess",
  "reciprocity", "directed"
)

#' Structural probe statistics for one network
#'
#' @param net A `network` object.
#' @param attr_name Name of the nodal attribute used for the homophily probes,
#'   or `NULL`. Missing attributes yield zeros rather than an error, so a prior
#'   without attributes still produces a full-width vector.
#'
#' @return A named numeric vector of length `length(POW_PROBE_NAMES)`.
#' @noRd
pow_net_probes <- function(net, attr_name = NULL) {

  n <- network::network.size(net)
  directed <- network::is.directed(net)

  A <- network::as.matrix.network(net, matrix.type = "adjacency")
  A <- matrix(as.numeric(A > 0), nrow = n, ncol = n)
  diag(A) <- 0

  ndyads <- if (directed) n * (n - 1) else n * (n - 1) / 2
  m <- if (directed) sum(A) else sum(A) / 2
  density <- if (ndyads > 0) m / ndyads else 0

  # Undirected projection: triangle and shared-partner counts are defined on it
  # for both regimes, which keeps the feature width the same either way.
  U <- if (directed) pmax(A, t(A)) else A
  deg <- rowSums(U)

  deg_mean <- mean(deg)
  deg_sd <- if (n > 1L) stats::sd(deg) else 0
  deg_cv <- if (deg_mean > 0) deg_sd / deg_mean else 0
  deg_max_rel <- if (n > 1L) max(deg) / (n - 1) else 0
  frac_isolates <- mean(deg == 0)

  # Star counts, scaled by the maximum the network could hold, so the feature
  # is comparable across sizes.
  twostar <- sum(choose(deg, 2))
  threestar <- sum(choose(deg, 3))
  twostar_rel <- if (n > 2L) twostar / (n * choose(n - 1, 2)) else 0
  threestar_rel <- if (n > 3L) threestar / (n * choose(n - 1, 3)) else 0

  U2 <- U %*% U
  triangles <- sum(diag(U2 %*% U)) / 6
  triangle_rel <- if (n > 2L) triangles / choose(n, 3) else 0
  transitivity <- if (twostar > 0) 3 * triangles / twostar else 0

  # Shared partners. ESP is counted over realised edges, DSP over all dyads.
  sp <- U2
  diag(sp) <- 0
  esp_vals <- sp[U > 0]
  esp_mean <- if (length(esp_vals)) mean(esp_vals) else 0
  esp_sd <- if (length(esp_vals) > 1L) stats::sd(esp_vals) else 0
  offdiag <- sp[upper.tri(sp)]
  dsp_mean <- if (length(offdiag)) mean(offdiag) else 0
  frac_dyads_shared <- if (length(offdiag)) mean(offdiag > 0) else 0

  # Degree assortativity: correlation of endpoint degrees across edges.
  el <- which(U > 0 & upper.tri(U), arr.ind = TRUE)
  deg_assort <- if (nrow(el) > 2L) {
    d1 <- deg[el[, 1L]]; d2 <- deg[el[, 2L]]
    v <- suppressWarnings(stats::cor(c(d1, d2), c(d2, d1)))
    if (is.finite(v)) v else 0
  } else 0

  # Homophily: share of edges joining equal-attribute nodes, and how far that
  # sits above what random mixing on the same attribute margins would give.
  homophily_obs <- 0
  homophily_excess <- 0
  if (!is.null(attr_name) &&
      attr_name %in% network::list.vertex.attributes(net)) {
    a <- network::get.vertex.attribute(net, attr_name)
    if (length(a) == n && nrow(el) > 0L) {
      homophily_obs <- mean(a[el[, 1L]] == a[el[, 2L]])
      p <- table(a) / n
      expected <- sum(p^2)
      homophily_excess <- homophily_obs - expected
    }
  }

  reciprocity <- if (directed && sum(A) > 0) sum(A * t(A)) / sum(A) else 0

  out <- c(
    n = n, log_n = log(n), density = density,
    deg_mean = deg_mean, deg_sd = deg_sd, deg_cv = deg_cv,
    deg_max_rel = deg_max_rel, frac_isolates = frac_isolates,
    twostar_rel = twostar_rel, threestar_rel = threestar_rel,
    triangle_rel = triangle_rel, transitivity = transitivity,
    deg_assort = deg_assort,
    esp_mean = esp_mean, esp_sd = esp_sd, dsp_mean = dsp_mean,
    frac_dyads_shared = frac_dyads_shared,
    homophily_obs = homophily_obs, homophily_excess = homophily_excess,
    reciprocity = reciprocity, directed = as.numeric(directed)
  )
  out[!is.finite(out)] <- 0
  out[POW_PROBE_NAMES]
}

#' Structural features for a sample of networks
#'
#' Reduces a list of networks to one row of probe statistics each. This is the
#' input to the set encoder, which learns how to pool them.
#'
#' @param nets A list of `network` objects, as returned by [pow_sim_networks()].
#' @param attr_name Nodal attribute used for the homophily probes, or `NULL`.
#'
#' @return A numeric matrix with one row per network and
#'   `length(POW_PROBE_NAMES)` columns.
#'
#' @examples
#' \donttest{
#' prior <- pow_net_prior(size ~ uniform(20, 30), density ~ uniform(0.1, 0.15),
#'                        node('gender') ~ bernoulli(p = 0.5))
#' spec  <- ergmpow:::pow_parse_spec(
#'   quote(-2.2 * edges + 0.8 * nodematch('gender')), directed = FALSE)
#' nets  <- pow_sim_networks(prior, spec, n_networks = 3)
#' pow_features(nets, attr_name = 'gender')
#' }
#' @export
pow_features <- function(nets, attr_name = NULL) {
  stopifnot(is.list(nets), length(nets) >= 1L)
  out <- t(vapply(nets, pow_net_probes, numeric(length(POW_PROBE_NAMES)),
                  attr_name = attr_name))
  colnames(out) <- POW_PROBE_NAMES
  out
}

#' Pool a set of per-network features into one vector
#'
#' A fixed, non-learned summary of a network bank: mean, standard deviation,
#' minimum and maximum of each probe. The trained model uses a learned DeepSets
#' encoder instead; this exists as the baseline that encoder has to beat, and as
#' the representation used when no model has been trained yet.
#'
#' Both are permutation-invariant, which is the property that matters: a sample
#' of networks has no meaningful order.
#'
#' @param feat A matrix from [pow_features()].
#' @return A named numeric vector of length `4 * ncol(feat)`.
#' @noRd
pow_pool_features <- function(feat) {
  stopifnot(is.matrix(feat))
  stats_of <- function(f, nm) {
    v <- apply(feat, 2L, f)
    stats::setNames(v, paste0(nm, "_", colnames(feat)))
  }
  sd_safe <- function(x) if (length(x) > 1L) stats::sd(x) else 0
  out <- c(stats_of(mean, "mean"), stats_of(sd_safe, "sd"),
           stats_of(min, "min"), stats_of(max, "max"))
  out[!is.finite(out)] <- 0
  out
}
