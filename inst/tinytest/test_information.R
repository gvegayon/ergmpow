# Generated using AI (Claude). Not yet reviewed by a human.
#
# Integration test of the information-matrix workflow: prior -> design formula
# -> pow_calc() / pow_curve(), checked against the brute-force pow_empirical().

net_desc <- pow_net_prior(
  size           ~ uniform(20, 35),
  density        ~ uniform(0.10, 0.14),
  node('gender') ~ bernoulli(p = 0.5)
)
fast <- list(n_setups = 12L, n_draws = 15L, burnin = 5000L)

# ---- required sample size from a design formula --------------------------------

set.seed(1)
req <- do.call(pow_calc, c(list(net_desc ~ 0.45 * nodematch('gender') + 0.2 * gwesp,
                                pow = c(0.8, 0.9)), fast))
expect_equal(names(req), c("key", "theta", "power", "n", "n_mcse", "binding"))
expect_equal(req$key, rep(c("nodematch", "gwesp"), 2L))
expect_equal(req$power, rep(c(0.8, 0.9), each = 2L))
expect_true(all(req$n >= 1 & req$n == round(req$n)))
expect_true(all(req$n_mcse >= 0))
# Exactly one term sets the study's sample size at each power, and it is the
# one needing the most networks.
for (p in c(0.8, 0.9)) {
  r <- req[req$power == p, ]
  expect_equal(sum(r$binding), 1L)
  expect_equal(r$n[r$binding], max(r$n))
}
# More power needs at least as many networks.
expect_true(all(req$n[req$power == 0.9] >= req$n[req$power == 0.8]))

# The answer is the smallest n that reaches the target on the power curve.
info <- attr(req, "information")
expect_inherits(info, "pow_information")
for (i in seq_len(nrow(req))) {
  at <- pow_curve(info, n = c(req$n[i] - 1, req$n[i]))
  at <- at[at$key == req$key[i], ]
  expect_true(at$power[2L] >= req$power[i])
  if (req$n[i] > 1) expect_true(at$power[1L] < req$power[i])
}

# Reusing the information gives the same answer without simulating again, and
# simulation settings are then flagged as ignored rather than silently dropped.
expect_equal(pow_calc(info, pow = c(0.8, 0.9))[, 1:6], req[, 1:6])
expect_warning(pow_calc(info, n_setups = 100), "ignored")

# Reproducible under set.seed().
set.seed(1)
again <- do.call(pow_calc, c(list(net_desc ~ 0.45 * nodematch('gender') + 0.2 * gwesp,
                                  pow = c(0.8, 0.9)), fast))
expect_equal(again$n, req$n)

# ---- the power curve -------------------------------------------------------------

pc <- pow_curve(info, n = c(2, 5, 20))
expect_equal(names(pc), c("key", "n", "power", "se"))
for (k in c("nodematch", "gwesp")) {
  d <- pc[pc$key == k, ]
  expect_true(all(diff(d$power) > 0))     # power rises with n
  expect_true(all(diff(d$se) < 0))        # standard errors shrink
}

# A null effect cannot be detected: its power is the test's size, and no number
# of networks reaches a target.
set.seed(2)
nul <- do.call(pow_calc, c(list(net_desc ~ 0 * nodematch('gender') + 0.2 * gwesp), fast))
expect_equal(nul$n[nul$key == "nodematch"], Inf)
expect_true(nul$binding[nul$key == "nodematch"])
expect_equal(pow_curve(attr(nul, "information"), n = 10, alpha = 0.05)$power[1L], 0.05)

# ---- agreement with brute-force simulation --------------------------------------
#
# The point of the method: the standard error it predicts should match the one
# obtained by actually fitting the model to simulated samples.

spec <- pow_spec(~ 0.45 * nodematch('gender'))
set.seed(3)
se_info <- pow_curve(pow_information(net_desc, spec), n = 8)$se
options(ergmpow.cores = 2L)
emp <- pow_empirical(net_desc, spec, n_grid = 8, E = 6, cache_dir = NULL)
expect_true(abs(se_info / emp$mean_se - 1) < 0.25)

# ---- errors a user can act on ---------------------------------------------------

expect_error(pow_calc(~ 0.5 * nodematch('gender')), "design formula")
expect_error(pow_calc(spec), "design formula")
not_prior <- list(size = 1)
expect_error(pow_calc(not_prior ~ 0.5 * gwesp), "pow_net_prior")
expect_error(pow_calc(net_desc ~ 0.5 * mutual), "undirected")
expect_error(pow_calc(net_desc ~ 0.5 * edges), "density")
expect_error(pow_calc(net_desc ~ 0.5 * gwesp, pow = 1.2))

# A statistic that cannot vary under the prior carries no information.
flat <- pow_net_prior(size ~ uniform(20, 30), density ~ uniform(0.1, 0.15),
                      node('gender') ~ bernoulli(p = 1))
expect_error(do.call(pow_calc, c(list(flat ~ 0.5 * nodematch('gender')), fast)),
             "singular")
