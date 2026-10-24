# Generated using AI (Claude). Not yet reviewed by a human.
#
# Integration test of the `pow_studies` dataset: every prior and specification
# builds, every computable effect names a model and a statistic, and one study
# runs through pow_information() and pow_curve().

expect_true(is.list(pow_studies) && length(pow_studies) > 0L)
cols <- c("effect", "hypothesis", "observed", "result", "model", "term", "n",
          "estimate", "se")

for (id in names(pow_studies)) {
  s <- pow_studies[[id]]
  expect_true(all(c("citation", "doi", "effects") %in% names(s)), info = id)
  expect_equal(names(s$effects), cols, info = id)
  expect_true(all(s$effects$result %in% c("null", "significant")), info = id)
  # Every model refers to a prior, and both build.
  for (m in s$models) {
    expect_true(m$prior %in% names(s$priors), info = id)
    expect_inherits(do.call(pow_net_prior, s$priors[[m$prior]]),
                    "pow_net_prior", info = id)
    expect_inherits(pow_spec(m$spec), "pow_spec", info = id)
  }
  computable <- !is.na(s$effects$term)
  expect_true(all(s$effects$model[computable] %in% names(s$models)), info = id)
  expect_true(all(s$effects$n[computable] >= 1), info = id)
}

# One study end to end: each effect's term is a statistic of its model.
s <- pow_studies$snijders2006
set.seed(1)
info <- pow_information(
  do.call(pow_net_prior, s$priors$firm),
  pow_spec(s$models$m2$spec),
  n_setups = 4L,
  n_draws  = 10L,
  burnin   = 2000L
)
pc <- pow_curve(info, n = 1)
expect_true(all(s$effects$term %in% pc$term))
expect_true(all(pc$power > 0 & pc$power <= 1))
