# Generated using AI (Claude). Not yet reviewed by a human.
#
# Statistical validation is opt-in because these 200 fits are too expensive
# for routine CRAN checks. Run with make test-slow, in the calibration CI job,
# and before releases. The default suite still exercises pow_empirical().
if (!identical(Sys.getenv("ERGMPOW_RUN_SLOW_TESTS"), "true")) {
  exit_file("Slow statistical checks are opt-in; run make test-slow.")
}

set.seed(31415)
prior <- pow_net_prior(
  size ~ uniform(20, 35),
  mean_degree ~ uniform(2.5, 3.5),
  node('gender') ~ bernoulli(p = 0.5)
)

# A null effect should be rejected at approximately the nominal alpha.
null_spec <- pow_spec(~ 0 * nodematch('gender'))
rn <- pow_empirical(prior, null_spec, n_grid = 15, E = 120, cache_dir = NULL,
                    ncores = 2L)
nm_n <- rn[rn$term == "nodematch.gender", ]
ci <- binom.test(nm_n$rejects, nm_n$E_eff, 0.05)$conf.int
expect_true(ci[1] <= 0.05 && ci[2] >= 0.05)

# Power should rise with sample size.
weak <- pow_spec(~ 0.45 * nodematch('gender'))
rw <- pow_empirical(prior, weak, n_grid = c(3, 25), E = 40, cache_dir = NULL,
                    ncores = 2L)
pw <- rw[rw$term == "nodematch.gender", ]
expect_true(pw$power[pw$n == 25] > pw$power[pw$n == 3])
