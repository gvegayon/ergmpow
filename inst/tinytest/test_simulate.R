# Generated using AI (Claude). Not yet reviewed by a human.
#
# Integration test of the simulation-and-fitting workflow: prior -> spec ->
# pow_sim_networks() -> pow_fit(). See AGENTS.md -- internal helpers
# (pow_edges_coef, pow_random_graph, pow_is_degenerate, pow_map_coef_names,
# pow_wald) are covered indirectly through this workflow, not tested directly.

set.seed(31415)

prior <- pow_net_prior(
  size           ~ uniform(20, 35),
  density        ~ uniform(0.10, 0.14),
  node('gender') ~ bernoulli(p = 0.5)
)
spec <- pow_spec(~ -2.1 * edges + 1.0 * nodematch('gender'), directed = FALSE)

# ---- pow_spec() --------------------------------------------------------------

expect_inherits(spec, "pow_spec")
expect_equal(spec$theta[["nodematch"]], 1.0)
expect_error(pow_spec("not a formula"), "one-sided")
expect_error(pow_spec(a ~ b), "one-sided")   # two-sided
expect_error(pow_spec(~ 2 * mutual, directed = FALSE), "not available")

# ---- pow_sim_networks() ------------------------------------------------------

nets <- pow_sim_networks(prior, spec, n_networks = 4)
expect_equal(length(nets), 4L)
expect_equal(length(attr(nets, "sizes")), 4L)
expect_true(all(attr(nets, "sizes") >= 20L & attr(nets, "sizes") <= 35L))
expect_false(any(attr(nets, "degenerate")))

# Supplying sizes overrides the prior, which is how a design point holds sizes
# fixed across replicates.
fixed <- pow_sim_networks(prior, spec, n_networks = 3, sizes = c(25, 25, 25))
expect_equal(vapply(fixed, network::network.size, numeric(1)), c(25, 25, 25))

# A specification without `edges` has no baseline tie propensity.
expect_error(
  pow_sim_networks(prior, pow_spec(~ 1.0 * nodematch('gender'), directed = FALSE),
                   n_networks = 2),
  "edges"
)

# ---- pow_fit() ----------------------------------------------------------------

fit <- pow_fit(nets, spec)
expect_true(attr(fit, "converged"))
expect_equal(sort(fit$key), c("edges", "nodematch"))
expect_true(all(is.finite(fit$se)) && all(fit$se > 0))
expect_equal(fit$truth[fit$key == "nodematch"], 1.0)

# A failed fit returns a zero-row frame flagged as not converged, rather than
# an error -- callers (notably pow_empirical()) rely on this to skip and move on.
bad <- pow_fit(list(network::network.initialize(3)), spec)
expect_equal(nrow(bad), 0L)
expect_false(attr(bad, "converged"))

# ---- parameter recovery is unbiased -------------------------------------------
#
# This is the correctness property everything downstream depends on: the
# simulator must recover the effect sizes it was given, not merely produce
# networks that look plausible.

recovered <- do.call(rbind, lapply(1:8, function(i) {
  set.seed(1000 + i)
  n <- pow_sim_networks(prior, spec, n_networks = 10)
  f <- pow_fit(n, spec)
  if (!attr(f, "converged")) return(NULL)
  f
}))
bias <- mean(recovered$estimate[recovered$key == "nodematch"]) - 1.0
expect_true(abs(bias) < 0.15)
