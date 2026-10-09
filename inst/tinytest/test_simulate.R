# Generated using AI (Claude). Not yet reviewed by a human.
#
# Integration test of the simulation-and-fitting workflow: prior -> spec ->
# pow_sim_networks() -> pow_fit(). See AGENTS.md -- internal helpers
# (pow_random_graph, pow_is_degenerate, pow_resolve_spec, pow_wald) are
# covered indirectly through this workflow, not tested directly.

set.seed(31415)

prior <- pow_net_prior(
  size           ~ uniform(20, 35),
  mean_degree    ~ uniform(2.5, 3.5),
  node('gender') ~ bernoulli(p = 0.5)
)
spec <- pow_spec(~ 1.0 * nodematch('gender'))

# ---- pow_sim_networks() ------------------------------------------------------

nets <- pow_sim_networks(prior, spec, n_networks = 6)
expect_equal(length(nets), 6L)
sz <- attr(nets, "sizes")
expect_true(all(sz >= 20L & sz <= 35L))
expect_false(any(attr(nets, "degenerate")))

# The mean-degree prior is respected, network by network: simulation is
# conditional on the edge count a mean-degree draw implies, so it cannot drift
# with the other terms. Allow one edge of rounding.
kbar <- attr(nets, "mean_degree")
slack <- 1 / sz
expect_true(all(kbar >= 2.5 - slack & kbar <= 3.5 + slack))
expect_equal(kbar, 2 * vapply(nets, network::network.edgecount, numeric(1)) / sz)

# ...and it really is the prior doing that: a different prior moves it.
dense_prior <- pow_net_prior(
  size ~ uniform(20, 35), mean_degree ~ uniform(9, 10),
  node('gender') ~ bernoulli(p = 0.5)
)
dn <- pow_sim_networks(dense_prior, spec, n_networks = 4)
expect_true(all(attr(dn, "mean_degree") > 8.5))

# Mean degree, not density, is held across sizes: networks of 10 and of 100
# nodes get the same number of ties per node, so the larger is far sparser.
hetero <- pow_net_prior(size ~ uniform(10, 100), mean_degree ~ constant(4),
                        node('gender') ~ bernoulli(p = 0.5))
hn <- pow_sim_networks(hetero, spec, n_networks = 2, sizes = c(10, 100))
expect_equal(attr(hn, "mean_degree"), c(4, 4))
expect_true(attr(hn, "density")[1] > 5 * attr(hn, "density")[2])

# Supplying sizes overrides the prior, which is how a design point holds sizes
# fixed across replicates.
fixed <- pow_sim_networks(prior, spec, n_networks = 3, sizes = c(25, 25, 25))
expect_equal(vapply(fixed, network::network.size, numeric(1)), c(25, 25, 25))

# A term that does not suit the prior's networks is caught up front, naming
# the term and ergm's reason, rather than failing every fit.
dir_spec <- pow_spec(~ 1 * mutual + 1.0 * nodematch('gender'))
expect_error(pow_sim_networks(prior, dir_spec, n_networks = 2), "`mutual`.*directed")
expect_error(
  pow_empirical(prior, dir_spec, n_grid = c(5, 10), E = 2, cache_dir = NULL),
  "`mutual`.*directed"
)
# ...and on a directed prior the same specification simulates.
dprior <- pow_net_prior(size ~ uniform(20, 25), mean_degree ~ uniform(2, 3),
                        node('gender') ~ bernoulli(p = 0.5), directed = TRUE)
dnets <- pow_sim_networks(dprior, dir_spec, n_networks = 2)
expect_true(all(vapply(dnets, network::is.directed, logical(1))))
# In a directed network the mean degree is the mean out-degree, edges / nodes.
dk <- attr(dnets, "mean_degree")
expect_equal(dk, vapply(dnets, network::network.edgecount, numeric(1)) /
                   attr(dnets, "sizes"))
expect_true(all(dk >= 2 - 1 / attr(dnets, "sizes") & dk <= 3 + 1 / attr(dnets, "sizes")))

# ---- pow_fit() ----------------------------------------------------------------

fit <- pow_fit(nets, spec)
expect_true(attr(fit, "converged"))
# Fitting is conditional on the edge count, so there is no edges coefficient.
expect_equal(fit$term, "nodematch.gender")
expect_true(all(is.finite(fit$se)) && all(fit$se > 0))
expect_equal(fit$truth, 1.0)

# Fits are reproducible from the seed in force when they are asked for, even
# though each one runs in its own R session, and whether or not it does.
set.seed(5); fa <- pow_fit(nets, spec)
set.seed(5); fb <- pow_fit(nets, spec)
set.seed(5); fc <- pow_fit(nets, spec, timeout = Inf)
expect_equal(fa$estimate, fb$estimate)
expect_equal(fa$estimate, fc$estimate)

# ...under a non-default generator too: the separate session must use the
# caller's generator, not its own default.
old_kind <- RNGkind("L'Ecuyer-CMRG")
set.seed(5); fl1 <- pow_fit(nets, spec)
set.seed(5); fl2 <- pow_fit(nets, spec, timeout = Inf)
RNGkind(old_kind[1L], old_kind[2L], old_kind[3L])
expect_equal(fl1$estimate, fl2$estimate)

# The estimator settings are a plain, printable object, and a fit under
# different settings still estimates the same model.
expect_inherits(pow_control(), "pow_control")
expect_error(pow_fit(nets, spec, control = list(m = 12)), "pow_control")
fh <- pow_fit(nets, spec, control = pow_control(m = 20L))
expect_true(attr(fh, "converged"))
expect_true(abs(fh$estimate - fit$estimate) < 0.2)
expect_true(abs(fh$se - fit$se) < 0.05)

# ---- the fit is conditional on each network's own edge count -------------------
#
# Regression: fitting through one combined network held only the TOTAL edge
# count, let edges move between networks, and so estimated a different model
# from the one that generated the data. For a kstar2 effect of -0.081 it returned
# -0.016 with a standard error of 0.002, twenty standard errors off. A star term
# is where it shows, because its statistic is tied to the edge count.

kprior <- pow_net_prior(size ~ uniform(30, 50), mean_degree ~ uniform(3, 5))
kspec <- pow_spec(~ -0.081 * kstar(2))
set.seed(7)
knets <- suppressWarnings(pow_sim_networks(kprior, kspec, n_networks = 40))
kfit <- pow_fit(knets, kspec)
expect_true(attr(kfit, "converged"))
expect_equal(kfit$term, "kstar2")
expect_true(abs(kfit$estimate - kfit$truth) < 4 * kfit$se)
# Standard errors are of the size the information matrix implies, not the
# order-of-magnitude-too-small values of the combined fit.
expect_true(kfit$se > 0.003)

# A failed fit returns a zero-row frame flagged as not converged, rather than
# an error -- callers (notably pow_empirical()) rely on this to skip and move on.
bad <- pow_fit(list(network::network.initialize(3)), spec)
expect_equal(nrow(bad), 0L)
expect_false(attr(bad, "converged"))

# ---- parameter recovery is unbiased -------------------------------------------
#
# This is the correctness property everything downstream depends on: the
# simulator and the fitter must agree, so that the effect sizes given are the
# ones recovered. A dyad-dependent term is included because that is where a
# mismatch between a conditional simulator and an unconditional fit shows up.

rspec <- pow_spec(~ 1.0 * nodematch('gender') + 0.4 * gwesp(0.5, fixed = TRUE))
recovered <- do.call(rbind, lapply(1:8, function(i) {
  set.seed(1000 + i)
  n <- pow_sim_networks(prior, rspec, n_networks = 10)
  f <- pow_fit(n, rspec)
  if (!attr(f, "converged")) return(NULL)
  f
}))
expect_true(nrow(recovered) >= 6L)
expect_equal(sort(unique(recovered$term)), c("gwesp.fixed.0.5", "nodematch.gender"))
for (k in unique(recovered$term)) {
  r <- recovered[recovered$term == k, ]
  expect_true(abs(mean(r$estimate - r$truth)) < 0.15)
}
