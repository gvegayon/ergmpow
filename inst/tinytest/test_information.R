# Integration test of the information-matrix workflow: prior -> design formula
# -> pow_calc() / pow_curve(), checked against the brute-force pow_empirical().

net_desc <- pow_net_prior(
  size           ~ uniform(20, 35),
  mean_degree    ~ 3,
  node('gender') ~ bernoulli(p = 0.5)
)
fast <- list(n_setups = 12L, n_draws = 15L, burnin = 5000L)

# ---- required sample size from a design formula --------------------------------

set.seed(1)
req <- do.call(pow_calc, c(list(net_desc ~ 0.45 * nodematch('gender') + 0.2 * gwesp(0.5, fixed = TRUE),
                                pow = c(0.8, 0.9)), fast))
expect_equal(names(req), c("term", "theta", "power", "n", "n_mcse", "binding"))
expect_equal(req$term, rep(c("nodematch.gender", "gwesp.fixed.0.5"), 2L))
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
  at <- at[at$term == req$term[i], ]
  expect_true(at$power[2L] >= req$power[i])
  if (req$n[i] > 1) expect_true(at$power[1L] < req$power[i])
}

# Reusing the information gives the same answer without simulating again, and
# simulation settings are then flagged as ignored rather than silently dropped.
expect_equal(pow_calc(info, pow = c(0.8, 0.9))[, 1:6], req[, 1:6])
expect_warning(pow_calc(info, n_setups = 100), "ignored")

# Reproducible under set.seed().
set.seed(1)
again <- do.call(pow_calc, c(list(net_desc ~ 0.45 * nodematch('gender') + 0.2 * gwesp(0.5, fixed = TRUE),
                                  pow = c(0.8, 0.9)), fast))
expect_equal(again$n, req$n)

# ---- the power curve -------------------------------------------------------------

pc <- pow_curve(info, n = c(2, 5, 20))
expect_equal(names(pc), c("term", "n", "power", "se"))
for (k in c("nodematch.gender", "gwesp.fixed.0.5")) {
  d <- pc[pc$term == k, ]
  expect_true(all(diff(d$power) > 0))     # power rises with n
  expect_true(all(diff(d$se) < 0))        # standard errors shrink
}

# A null effect cannot be detected: its power is the test's size, and no number
# of networks reaches a target.
set.seed(2)
nul <- do.call(pow_calc, c(list(net_desc ~ 0 * nodematch('gender') +
                                  0.2 * gwesp(0.5, fixed = TRUE)), fast))
expect_equal(nul$n[nul$term == "nodematch.gender"], Inf)
expect_true(nul$binding[nul$term == "nodematch.gender"])
expect_equal(pow_curve(attr(nul, "information"), n = 10, alpha = 0.05)$power[1L], 0.05)

# ---- agreement with brute-force simulation --------------------------------------
#
# The point of the method: the standard error it predicts should match the one
# obtained by actually fitting the model to simulated samples.

# Fitting the samples takes a while, so this runs at home only (see
# tests/tinytest.R), not on CRAN.
spec <- pow_spec(~ 0.45 * nodematch('gender'))
if (at_home()) {
  set.seed(3)
  se_info <- pow_curve(pow_information(net_desc, spec), n = 8)$se
  emp <- pow_empirical(
    net_desc,
    spec,
    n_grid    = 8,
    E         = 6,
    cache_dir = NULL,
    ncores    = 2L,
    seed      = 1L
  )
  expect_true(abs(se_info / emp$mean_se - 1) < 0.25)
}

# ---- errors a user can act on ---------------------------------------------------

expect_error(pow_calc(~ 0.5 * nodematch('gender')), "design formula")
expect_error(pow_calc(spec), "design formula")
not_prior <- list(size = 1)
expect_error(pow_calc(not_prior ~ 0.5 * mutual), "pow_net_prior")
expect_error(pow_calc(net_desc ~ 0.5 * edges), "mean_degree")
expect_error(pow_calc(net_desc ~ 0.5 * mutual, pow = 1.2))

# Terms are checked by ergm against networks from the prior, and the error
# names the term and passes on ergm's reason.
expect_error(pow_calc(net_desc ~ 0.5 * mutual), "`mutual`.*directed")
expect_error(pow_calc(net_desc ~ 0.5 * nodematch('race')), "`nodematch\\(\"race\"\\)`")
expect_error(pow_calc(net_desc ~ 0.5 * notaterm), "notaterm")
# A curved term cannot be simulated at a fixed effect size; the error says how
# to fix the decay.
expect_error(pow_calc(net_desc ~ -0.5 * gwdegree), "fixed = TRUE")
# A term with several statistics needs one effect size, or one per statistic.
expect_error(pow_calc(net_desc ~ c(1, 2, 3) * degree(1:2)), "2 statistic")

# A statistic that cannot vary under the prior carries no information.
flat <- pow_net_prior(size ~ uniform(20, 30), mean_degree ~ 3,
                      node('gender') ~ bernoulli(p = 1))
expect_error(do.call(pow_calc, c(list(flat ~ 0.5 * nodematch('gender')), fast)),
             "singular")

# ---- any ergm term with fixed coefficients ------------------------------------------
#
# There is no list of supported terms: gwdegree, nodefactor with several levels,
# and attributes beyond the first all work, and come out named as ergm names
# their statistics.

race_desc <- pow_net_prior(
  size           ~ uniform(20, 35),
  mean_degree    ~ 3,
  node('gender') ~ bernoulli(p = 0.5),
  node('race')   ~ categorical(c(0.5, 0.45, 0.05))
)
set.seed(4)
gw <- do.call(pow_calc, c(list(race_desc ~ -0.5 * gwdegree(0.5, fixed = TRUE) +
                                 0.4 * nodematch('gender') +
                                 c(0.3, -0.2) * nodefactor('race', levels = I(2:3))),
                          fast))
expect_equal(gw$term, c("gwdeg.fixed.0.5", "nodematch.gender",
                        "nodefactor.race.2", "nodefactor.race.3"))
expect_equal(gw$theta, c(-0.5, 0.4, 0.3, -0.2))
expect_true(all(gw$n >= 1))
expect_equal(sum(gw$binding), 1L)

# Left to ergm, the levels of a rare category depend on whether a network
# happens to contain it, so the statistics would differ between networks. That
# is caught, with the fix in the message.
set.seed(4)
expect_error(do.call(pow_calc, c(list(race_desc ~ 0.3 * nodefactor('race')), fast)),
             "levels")

# The brute-force fit estimates the same statistics, and agrees with the
# information matrix on their standard errors.
# At home only, like the comparison above.
if (at_home()) {
  gspec <- pow_spec(~ -0.5 * gwdegree(0.5, fixed = TRUE) + 0.4 * nodematch('gender'))
  set.seed(5)
  gcurve <- pow_curve(pow_information(race_desc, gspec), n = 10)
  gemp <- pow_empirical(
    race_desc,
    gspec,
    n_grid    = 10,
    E         = 6,
    cache_dir = NULL,
    seed      = 1L
  )
  expect_equal(gemp$term, gcurve$term)
  expect_equal(gemp$truth, c(-0.5, 0.4))
  expect_true(all(abs(gcurve$se / gemp$mean_se - 1) < 0.35))
}
