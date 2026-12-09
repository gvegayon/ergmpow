# Generated using AI (Claude). Not yet reviewed by a human.
#
# pow_spec() through its public behaviour: what it accepts, what it rejects up
# front, and how it prints. Which ergm terms work is decided by ergm against
# networks from the prior, so that is tested through pow_calc() in
# test_information.R.

# ---- what a specification holds -------------------------------------------------

s <- pow_spec(~ 0.8 * nodematch('gender') + gwesp(0.5, fixed = TRUE) * 0.3 +
                mutual + c(0.2, -0.1) * nodefactor('race', levels = I(2:3)))
expect_inherits(s, "pow_spec")
expect_equal(s$terms, c('nodematch("gender")', "gwesp(0.5, fixed = TRUE)", "mutual",
                        'nodefactor("race", levels = I(2:3))'))
# A bare term has effect size 1, and either side of `*` can carry the number.
expect_equal(s$coef, list(0.8, 0.3, 1, c(0.2, -0.1)))

# Coefficients are read in the formula's environment, so they can be variables.
eff <- -0.4
expect_equal(pow_spec(~ eff * gwdegree(0.5, fixed = TRUE))$coef, list(-0.4))

out <- capture.output(print(s))
expect_true(any(grepl("nodematch", out)))
expect_true(any(grepl("+0.200, -0.100", out, fixed = TRUE)))

# ---- errors a user can act on ---------------------------------------------------

expect_error(pow_spec("not a formula"), "one-sided")
expect_error(pow_spec(a ~ b), "one-sided")
expect_error(pow_spec(~ 1 * mutual - 1 * nodematch('gender')), "negative coefficients")
expect_error(pow_spec(~ mutual + 2 * mutual), "more than once")
expect_error(pow_spec(~ nope * mutual), "effect size")

# The edge count is set by the prior, so edges cannot be given an effect size; the
# user is told why and where the edge count is set instead, in either mode.
expect_error(pow_spec(~ -2 * edges + 1 * nodematch('gender')),
             "calibrated to the mean degree.*fixing each network's edge count")
expect_error(pow_spec(~ 0.3 * edges_logn + 1 * nodematch('gender')),
             "belongs in the prior")
expect_error(pow_spec(~ edges), "cannot be given an effect size")
