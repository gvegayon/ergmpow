# Generated using AI (Claude). Not yet reviewed by a human.
#
# Integration test of the simulation-and-fitting workflow: prior -> spec ->
# pow_sim_networks() -> pow_fit(). See AGENTS.md -- internal helpers
# (pow_random_graph, pow_is_degenerate, pow_map_coef_names, pow_wald) are
# covered indirectly through this workflow, not tested directly.

set.seed(31415)

prior <- pow_net_prior(
  size           ~ uniform(20, 35),
  density        ~ uniform(0.10, 0.14),
  node('gender') ~ bernoulli(p = 0.5)
)
spec <- pow_spec(~ 1.0 * nodematch('gender'), directed = FALSE)

# ---- pow_spec() --------------------------------------------------------------

expect_inherits(spec, "pow_spec")
expect_equal(spec$theta[["nodematch"]], 1.0)
expect_error(pow_spec("not a formula"), "one-sided")
expect_error(pow_spec(a ~ b), "one-sided")   # two-sided
expect_error(pow_spec(~ 2 * mutual, directed = FALSE), "not available")

# ---- pow_sim_networks() ------------------------------------------------------

nets <- pow_sim_networks(prior, spec, n_networks = 6)
expect_equal(length(nets), 6L)
sz <- attr(nets, "sizes")
expect_true(all(sz >= 20L & sz <= 35L))
expect_false(any(attr(nets, "degenerate")))

# The density prior is respected, network by network: simulation is conditional
# on the edge count a density draw implies, so density cannot drift with the
# other terms. Allow one edge of rounding.
dens <- attr(nets, "density")
slack <- 1 / (sz * (sz - 1) / 2)
expect_true(all(dens >= 0.10 - slack & dens <= 0.14 + slack))

# ...and it really is the prior doing that: a different prior moves it.
dense_prior <- pow_net_prior(
  size ~ uniform(20, 35), density ~ uniform(0.30, 0.34),
  node('gender') ~ bernoulli(p = 0.5)
)
dn <- pow_sim_networks(dense_prior, spec, n_networks = 4)
expect_true(all(attr(dn, "density") > 0.25))

# Supplying sizes overrides the prior, which is how a design point holds sizes
# fixed across replicates.
fixed <- pow_sim_networks(prior, spec, n_networks = 3, sizes = c(25, 25, 25))
expect_equal(vapply(fixed, network::network.size, numeric(1)), c(25, 25, 25))

# A prior and a specification that disagree about directedness are caught up
# front, with a message that says how to fix it, rather than failing every fit.
dir_spec <- pow_spec(~ 1 * mutual + 1.0 * nodematch('gender'), directed = TRUE)
expect_error(pow_sim_networks(prior, dir_spec, n_networks = 2),
             "undirected networks but the specification is directed")
expect_error(
  pow_empirical(prior, dir_spec, n_grid = c(5, 10), E = 2, cache_dir = NULL),
  "directed = TRUE"
)

# ---- pow_fit() ----------------------------------------------------------------

fit <- pow_fit(nets, spec)
expect_true(attr(fit, "converged"))
# Fitting is conditional on the edge count, so there is no edges coefficient.
expect_equal(fit$key, "nodematch")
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

# Estimation is by stochastic approximation unless asked otherwise, and the two
# methods agree: they estimate the same model.
expect_equal(pow_control()$main.method, "Stochastic-Approximation")
fm <- pow_fit(nets, spec, control = pow_control("MCMLE"))
expect_true(attr(fm, "converged"))
expect_true(abs(fm$estimate - fit$estimate) < 0.15)
expect_true(abs(fm$se - fit$se) < 0.05)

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

rspec <- pow_spec(~ 1.0 * nodematch('gender') + 0.4 * gwesp, directed = FALSE)
recovered <- do.call(rbind, lapply(1:8, function(i) {
  set.seed(1000 + i)
  n <- pow_sim_networks(prior, rspec, n_networks = 10)
  f <- pow_fit(n, rspec)
  if (!attr(f, "converged")) return(NULL)
  f
}))
expect_true(nrow(recovered) >= 6L)
for (k in c("nodematch", "gwesp")) {
  bias <- mean(recovered$estimate[recovered$key == k]) - rspec$theta[[k]]
  expect_true(abs(bias) < 0.15)
}
