# Generated using AI (Claude). Not yet reviewed by a human.
#
# Integration test of the regular ERGM's calibration: a prior with a target
# mean degree and a fixed edges_logn -> pow_calibrate() -> pow_information() ->
# pow_calc() and pow_curve(), with the edge count left free.

net_desc <- pow_net_prior(
  size           ~ uniform(20, 60),
  mean_degree    ~ 3,
  edges_logn     ~ -1,
  node('gender') ~ bernoulli(p = 0.5)
)
fast <- list(n_setups = 10L, n_draws = 10L, burnin = 5000L)

# ---- the prior ------------------------------------------------------------------

expect_equal(net_desc$edges_logn, -1)
expect_equal(net_desc$mean_degree$name, "constant")
out <- capture.output(print(net_desc))
expect_true(any(grepl("calibrated", out)))
expect_true(any(grepl("edges_logn", out)))
# A conditional prior has no edges_logn.
cond <- pow_net_prior(size ~ uniform(20, 30), mean_degree ~ uniform(3, 4),
                      conditional = TRUE)
expect_null(cond$edges_logn)
expect_true(any(grepl("conditional", capture.output(print(cond)))))

# The target must be one positive number, and edges_logn a fixed number.
expect_error(
  pow_net_prior(size ~ uniform(20, 30), mean_degree ~ uniform(2, 4),
                edges_logn ~ -1),
  "single positive"
)
expect_error(
  pow_net_prior(size ~ uniform(20, 30), mean_degree ~ 3,
                edges_logn ~ normal(-1, 0.1)),
  "fixed coefficient"
)
# Density is still not accepted in either mode.
expect_error(
  pow_net_prior(size ~ uniform(20, 30), density ~ 0.1, edges_logn ~ -1),
  "mean_degree"
)

# ---- calibration hits the target ---------------------------------------------------

spec <- pow_spec(~ 0.5 * nodematch('gender'))
set.seed(11)
cal <- do.call(pow_calibrate, c(list(net_desc, spec), fast))
expect_inherits(cal, "pow_calibration")
expect_equal(cal$edges_logn, -1)
expect_equal(cal$target, 3)
expect_true(abs(cal$mean_degree / 3 - 1) < 0.02)
expect_equal(names(cal$trace), c("iter", "edges", "mean_degree"))
expect_true(any(grepl("target 3", capture.output(print(cal)))))

# Clustering raises the mean degree at a given edges coefficient, so the
# calibration has to lower it to hold the target.
cspec <- pow_spec(~ 0.5 * nodematch('gender') + 0.3 * gwesp(0.5, fixed = TRUE))
set.seed(11)
ccal <- do.call(pow_calibrate, c(list(net_desc, cspec), fast))
expect_true(abs(ccal$mean_degree / 3 - 1) < 0.02)
expect_true(ccal$edges < cal$edges)

# A weaker size penalty needs a lower edges coefficient for the same mean degree.
half <- pow_net_prior(
  size           ~ uniform(20, 60),
  mean_degree    ~ 3,
  edges_logn     ~ -0.5,
  node('gender') ~ bernoulli(p = 0.5)
)
set.seed(11)
hcal <- do.call(pow_calibrate, c(list(half, spec), fast))
expect_true(abs(hcal$mean_degree / 3 - 1) < 0.02)
expect_true(hcal$edges < cal$edges)

# Reproducible under set.seed().
set.seed(11)
expect_equal(do.call(pow_calibrate, c(list(net_desc, spec), fast))$edges, cal$edges)

# ---- power from the calibrated information -------------------------------------------

set.seed(12)
info <- do.call(pow_information, c(list(net_desc, cspec, calibration = ccal), fast))
expect_inherits(info, "pow_information")
# The edges coefficient is part of the information, as a nuisance...
expect_equal(rownames(info$info), c("edges", "nodematch.gender", "gwesp.fixed.0.5"))
# ...and the networks simulated with it are near the target.
expect_true(abs(info$mean_degree / 3 - 1) < 0.1)
expect_true(any(grepl("target 3", capture.output(print(info)))))

req <- pow_calc(info, pow = c(0.8, 0.9))
expect_equal(req$term, rep(c("nodematch.gender", "gwesp.fixed.0.5"), 2L))
expect_true(all(req$n >= 1 & req$n == round(req$n)))
expect_true(all(is.finite(req$n_mcse)))
pc <- pow_curve(info, n = c(2, 5, 20))
expect_false("edges" %in% pc$term)
expect_true(all(diff(pc$se[pc$term == "nodematch.gender"]) < 0))

# Accounting for the edges nuisance can only widen the standard errors.
naive <- 1 / diag(info$info)[c("nodematch.gender", "gwesp.fixed.0.5")]
expect_true(all(pc$se[pc$n == 2]^2 * 2 >= naive))

# The design-formula shortcut calibrates on its own.
set.seed(13)
quick <- do.call(pow_calc, c(list(net_desc ~ 0.5 * nodematch('gender')), fast))
expect_equal(quick$term, "nodematch.gender")
expect_inherits(attr(quick, "information")$calibration, "pow_calibration")

# ---- errors a user can act on --------------------------------------------------------

# A calibration belongs to one prior and specification.
expect_error(do.call(pow_information, c(list(net_desc, spec, calibration = ccal), fast)),
             "same prior")
expect_error(pow_information(cond, spec, calibration = cal), "regular ERGM")
expect_error(pow_calibrate(cond, spec), "conditional")
# Neither edges nor edges_logn can be given an effect size.
expect_error(pow_calc(net_desc ~ 0.5 * edges), "calibrated")
expect_error(pow_calc(net_desc ~ -1 * edges_logn), "belongs in the prior")
# A target the networks cannot reach.
dense <- pow_net_prior(size ~ uniform(10, 12), mean_degree ~ 15, edges_logn ~ -1)
expect_error(pow_calibrate(dense, pow_spec(~ 0.1 * gwesp(0.5, fixed = TRUE))),
             "not reachable")
# The calibration carries over to simulation, which pow_fit() then fits with
# the same size adjustment.
sn <- pow_sim_networks(net_desc, spec, 2, calibration = cal, burnin = 5000L)
expect_equal(attr(sn, "calibration")$edges_logn, -1)
