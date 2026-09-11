# Generated using AI (Claude). Not yet reviewed by a human.
#
# End-to-end exercise of the simulation engine. Deliberately restricted to a
# dyad-independent model (edges + nodematch), where ergm's MLE is the
# pseudolikelihood estimate and fitting is fast enough to run on every check.
# Dyad-dependent models cost seconds per fit and are exercised in data-raw/.

set.seed(31415)
options(ergmpow.cores = 2L)

prior <- pow_net_prior(
  size           ~ uniform(20, 35),
  density        ~ uniform(0.10, 0.14),
  node('gender') ~ bernoulli(p = 0.5)
)
spec <- ergmpow:::pow_parse_spec(
  quote(-2.1 * edges + 1.0 * nodematch('gender')), directed = FALSE)

# ---- simulation round trip --------------------------------------------------

nets <- pow_sim_networks(prior, spec, n_networks = 4)
expect_equal(length(nets), 4L)
expect_equal(length(attr(nets, "sizes")), 4L)
expect_equal(length(attr(nets, "density")), 4L)
expect_true(all(attr(nets, "sizes") >= 20L & attr(nets, "sizes") <= 35L))
expect_false(any(attr(nets, "degenerate")))

# Supplying sizes overrides the prior, which is how a design point holds sizes
# fixed across replicates.
fixed <- pow_sim_networks(prior, spec, n_networks = 3, sizes = c(25, 25, 25))
expect_equal(vapply(fixed, network::network.size, numeric(1)), c(25, 25, 25))

# A specification without edges has no baseline tie propensity and must error
# rather than silently simulating something else.
expect_error(
  pow_sim_networks(prior,
                   ergmpow:::pow_parse_spec(quote(1.0 * nodematch('gender')),
                                            directed = FALSE),
                   n_networks = 2),
  "edges"
)

# ---- fitting ----------------------------------------------------------------

fit <- pow_fit(nets, spec)
expect_true(attr(fit, "converged"))
expect_equal(sort(fit$key), c("edges", "nodematch"))
expect_true(all(is.finite(fit$se)) && all(fit$se > 0))
expect_equal(fit$truth[fit$key == "nodematch"], 1.0)

# ---- pow_empirical shape ----------------------------------------------------

cdir <- file.path(tempdir(), paste0("ergmpow-it-", as.integer(runif(1, 1e6, 1e7))))
on.exit(unlink(cdir, recursive = TRUE), add = TRUE)

r <- pow_empirical(prior, spec, n_grid = c(4, 8), E = 6, cache_dir = cdir)
expect_true(all(c("n", "key", "truth", "E_eff", "rejects", "power",
                  "coverage", "mean_se") %in% names(r)))
expect_equal(sort(unique(r$n)), c(4, 8))
expect_true(all(r$power >= 0 & r$power <= 1))
expect_true(all(r$rejects <= r$E_eff))
expect_true(is.numeric(attr(r, "fail_rate")))

# Standard errors must shrink as more networks are added; this is the single
# clearest sign that the multilevel model is pooling information correctly.
nm <- r[r$key == "nodematch", ]
expect_true(nm$mean_se[nm$n == 8] < nm$mean_se[nm$n == 4])

# ---- cache actually hits ----------------------------------------------------

expect_true(length(list.files(cdir, recursive = TRUE)) > 0L)
r2 <- pow_empirical(prior, spec, n_grid = c(4, 8), E = 6, cache_dir = cdir)
# A cache hit must reproduce the first run exactly, not merely approximately.
expect_equal(r$power, r2$power)
expect_equal(r$rejects, r2$rejects)
expect_equal(r$mean_se, r2$mean_se)

# Results must not depend on how many cores the work happened to be split over.
options(ergmpow.cores = 1L)
r3 <- pow_empirical(prior, spec, n_grid = c(4, 8), E = 6, cache_dir = NULL)
options(ergmpow.cores = 2L)
expect_equal(r$rejects, r3$rejects)

# ---- power rises with sample size -------------------------------------------

# A modest effect, so that power is neither floored nor saturated at either end.
weak <- ergmpow:::pow_parse_spec(
  quote(-2.1 * edges + 0.45 * nodematch('gender')), directed = FALSE)
rw <- pow_empirical(prior, weak, n_grid = c(3, 25), E = 40, cache_dir = NULL)
pw <- rw[rw$key == "nodematch", ]
expect_true(pw$power[pw$n == 25] > pw$power[pw$n == 3])
