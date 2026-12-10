# Integration test of the simulation-and-fitting workflow: prior -> spec ->
# pow_sim_networks() -> pow_fit(), for the regular ERGM (the default) and the
# conditional one. See AGENTS.md -- internal helpers (pow_random_graph,
# pow_is_degenerate, pow_resolve_spec, pow_wald, the workers) are covered
# indirectly through this workflow, not tested directly.

set.seed(31415)

prior <- pow_net_prior(
  size           ~ uniform(20, 35),
  mean_degree    ~ 3,
  node('gender') ~ bernoulli(p = 0.5)
)
spec <- pow_spec(~ 1.0 * nodematch('gender'))
cal <- pow_calibrate(prior, spec, n_setups = 10L, burnin = 5000L)

# ---- pow_sim_networks(): the regular ERGM ---------------------------------------

nets <- pow_sim_networks(prior, spec, n_networks = 6, calibration = cal)
expect_equal(length(nets), 6L)
sz <- attr(nets, "sizes")
expect_true(all(sz >= 20L & sz <= 35L))
expect_false(any(attr(nets, "degenerate")))
expect_false(attr(nets, "conditional"))
expect_inherits(attr(nets, "calibration"), "pow_calibration")

# The edge count is free, so networks differ in their mean degree, but on
# average they sit near the target the edges coefficient was calibrated to.
kbar <- attr(nets, "mean_degree")
expect_equal(kbar, 2 * vapply(nets, network::network.edgecount, numeric(1)) / sz)
expect_true(abs(mean(kbar) - 3) < 1)

# Supplying sizes overrides the prior, which is how a design point holds sizes
# fixed across replicates.
fixed <- pow_sim_networks(prior, spec, n_networks = 3, sizes = c(25, 25, 25),
                          calibration = cal)
expect_equal(vapply(fixed, network::network.size, numeric(1)), c(25, 25, 25))

# A calibration belongs to one prior and specification.
other <- pow_spec(~ 0.5 * nodematch('gender'))
expect_error(pow_sim_networks(prior, other, 2, calibration = cal), "same prior")

# A term that does not suit the prior's networks is caught up front, naming
# the term and ergm's reason, rather than failing every fit.
dir_spec <- pow_spec(~ 1 * mutual + 1.0 * nodematch('gender'))
expect_error(pow_sim_networks(prior, dir_spec, n_networks = 2), "`mutual`.*directed")
expect_error(
  pow_empirical(prior, dir_spec, n_grid = c(5, 10), E = 2, cache_dir = NULL),
  "`mutual`.*directed"
)

# ---- pow_fit(): the regular ERGM, with ergm ---------------------------------------

fit <- pow_fit(nets, spec)
expect_true(attr(fit, "converged"))
# The edges coefficient is a nuisance: estimated, reported apart, not tested.
expect_equal(fit$term, "nodematch.gender")
expect_true(all(is.finite(fit$se)) && all(fit$se > 0))
expect_equal(fit$truth, 1.0)
expect_equal(names(attr(fit, "edges")), c("estimate", "se"))

# Arguments in `...` go to ergm(), so its defaults can be overridden...
fq <- pow_fit(nets, spec, eval.loglik = FALSE,
              control = ergm::control.ergm(MCMLE.maxit = 10))
expect_true(attr(fq, "converged"))
expect_equal(fq$estimate, fit$estimate, tolerance = 1e-6)
# ...except those pow_fit() sets itself.
expect_error(pow_fit(nets, spec, constraints = ~edges), "set by pow_fit")

# A dyad-dependent term is fitted by MCMC, and fits are reproducible from the
# seed in force when they are asked for, even though each one runs in its own
# R session, and whether or not it does.
gspec <- pow_spec(~ 1.0 * nodematch('gender') + 0.3 * gwesp(0.5, fixed = TRUE))
gcal <- pow_calibrate(prior, gspec, n_setups = 10L, burnin = 5000L)
gnets <- pow_sim_networks(prior, gspec, n_networks = 6, calibration = gcal)
set.seed(5); fa <- pow_fit(gnets, gspec)
set.seed(5); fb <- pow_fit(gnets, gspec)
set.seed(5); fc <- pow_fit(gnets, gspec, timeout = Inf)
expect_true(attr(fa, "converged"))
expect_equal(fa$term, c("nodematch.gender", "gwesp.fixed.0.5"))
expect_equal(fa$estimate, fb$estimate)
expect_equal(fa$estimate, fc$estimate)

# A failed fit returns a zero-row frame flagged as not converged, rather than
# an error -- callers (notably pow_empirical()) rely on this to skip and move on.
bad <- pow_fit(list(network::network.initialize(3)), spec)
expect_equal(nrow(bad), 0L)
expect_false(attr(bad, "converged"))

# ---- parameter recovery is unbiased ---------------------------------------------
#
# This is the correctness property everything downstream depends on: the
# simulator and the fitter must agree, so that the effect sizes given are the
# ones recovered.

# Six fits of ten networks each: at home only (see tests/tinytest.R).
if (at_home()) {
  recovered <- do.call(rbind, lapply(1:6, function(i) {
    set.seed(1000 + i)
    n <- pow_sim_networks(prior, gspec, n_networks = 10, calibration = gcal)
    f <- pow_fit(n, gspec, eval.loglik = FALSE)
    if (!attr(f, "converged")) return(NULL)
    f
  }))
  expect_true(nrow(recovered) >= 2L * 5L)
  for (k in unique(recovered$term)) {
    r <- recovered[recovered$term == k, ]
    expect_true(abs(mean(r$estimate - r$truth)) < 0.15)
  }
}

# ---- the conditional ERGM ---------------------------------------------------------

cprior <- pow_net_prior(
  size           ~ uniform(20, 35),
  mean_degree    ~ uniform(2.5, 3.5),
  node('gender') ~ bernoulli(p = 0.5),
  conditional    = TRUE
)
cnets <- pow_sim_networks(cprior, spec, n_networks = 6)
expect_true(attr(cnets, "conditional"))
expect_null(attr(cnets, "calibration"))
expect_error(pow_sim_networks(cprior, spec, 2, calibration = cal), "regular ERGM")

# The mean-degree prior is respected, network by network: simulation is
# conditional on the edge count a mean-degree draw implies, so it cannot drift
# with the other terms. Allow one edge of rounding.
csz <- attr(cnets, "sizes")
ck <- attr(cnets, "mean_degree")
expect_true(all(ck >= 2.5 - 1 / csz & ck <= 3.5 + 1 / csz))

# ...and it really is the prior doing that: a different prior moves it.
dense_prior <- pow_net_prior(
  size ~ uniform(20, 35), mean_degree ~ uniform(9, 10),
  node('gender') ~ bernoulli(p = 0.5), conditional = TRUE
)
dn <- pow_sim_networks(dense_prior, spec, n_networks = 4)
expect_true(all(attr(dn, "mean_degree") > 8.5))

# Mean degree, not density, is held across sizes: networks of 10 and of 100
# nodes get the same number of ties per node, so the larger is far sparser.
hetero <- pow_net_prior(size ~ uniform(10, 100), mean_degree ~ constant(4),
                        node('gender') ~ bernoulli(p = 0.5), conditional = TRUE)
hn <- pow_sim_networks(hetero, spec, n_networks = 2, sizes = c(10, 100))
expect_equal(attr(hn, "mean_degree"), c(4, 4))
expect_true(attr(hn, "density")[1] > 5 * attr(hn, "density")[2])

# On a directed prior a directed specification simulates, and the mean degree
# is the mean out-degree, edges / nodes.
dprior <- pow_net_prior(size ~ uniform(20, 25), mean_degree ~ uniform(2, 3),
                        node('gender') ~ bernoulli(p = 0.5), directed = TRUE,
                        conditional = TRUE)
dnets <- pow_sim_networks(dprior, dir_spec, n_networks = 2)
expect_true(all(vapply(dnets, network::is.directed, logical(1))))
dk <- attr(dnets, "mean_degree")
expect_equal(dk, vapply(dnets, network::network.edgecount, numeric(1)) /
                   attr(dnets, "sizes"))
expect_true(all(dk >= 2 - 1 / attr(dnets, "sizes") & dk <= 3 + 1 / attr(dnets, "sizes")))

# The fit is conditional too: no edges coefficient at all.
cfit <- pow_fit(cnets, spec)
expect_true(attr(cfit, "converged"))
expect_equal(cfit$term, "nodematch.gender")
expect_null(attr(cfit, "edges"))

# Its estimator settings are a plain, printable object, the only thing `...`
# takes in this mode, and a fit under different settings estimates the same
# model.
expect_inherits(pow_control(), "pow_control")
expect_error(pow_fit(cnets, spec, control = list(m = 12)), "pow_control")
expect_error(pow_fit(cnets, spec, eval.loglik = FALSE), "only `control`")
fh <- pow_fit(cnets, spec, control = pow_control(m = 20L))
expect_true(attr(fh, "converged"))
expect_true(abs(fh$estimate - cfit$estimate) < 0.2)
expect_true(abs(fh$se - cfit$se) < 0.05)

# Reproducible under a non-default generator: the separate session must use
# the caller's generator, not its own default.
old_kind <- RNGkind("L'Ecuyer-CMRG")
set.seed(5); fl1 <- pow_fit(cnets, spec)
set.seed(5); fl2 <- pow_fit(cnets, spec, timeout = Inf)
RNGkind(old_kind[1L], old_kind[2L], old_kind[3L])
expect_equal(fl1$estimate, fl2$estimate)

# Regression: fitting through one combined network held only the TOTAL edge
# count, let edges move between networks, and so estimated a different model
# from the one that generated the data. For a kstar2 effect of -0.081 it returned
# -0.016 with a standard error of 0.002, twenty standard errors off. A star term
# is where it shows, because its statistic is tied to the edge count.
kprior <- pow_net_prior(size ~ uniform(30, 50), mean_degree ~ uniform(3, 5),
                        conditional = TRUE)
kspec <- pow_spec(~ -0.081 * kstar(2))
set.seed(7)
knets <- suppressWarnings(pow_sim_networks(kprior, kspec, n_networks = 40))
kfit <- pow_fit(knets, kspec)
expect_true(attr(kfit, "converged"))
expect_equal(kfit$term, "kstar2")
expect_true(abs(kfit$estimate - kfit$truth) < 4 * kfit$se)
expect_true(kfit$se > 0.003)
