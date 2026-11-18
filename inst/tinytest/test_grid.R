# Generated using AI (Claude). Not yet reviewed by a human.
#
# Integration test of pow_grid(): power over numbers of networks and network
# sizes, from a design formula, through the same path a user takes.

net_desc <- pow_net_prior(
  size           ~ uniform(20, 30),
  mean_degree    ~ uniform(2.5, 3.5),
  node('gender') ~ bernoulli(p = 0.5)
)

g <- pow_grid(
  net_desc ~ 1 * nodematch('gender'),
  n         = c(5, 20),
  net_sizes = c(15, 25),
  plot      = FALSE,
  ncores    = 1,
  n_setups  = 6,
  n_draws   = 10,
  burnin    = 2000
)

# One row per term, number of networks and size, with pow_curve()'s columns
# and the size added.
expect_true(all(c("term", "n", "power", "se", "net_size") %in% names(g)))
expect_equal(nrow(g), 4L)
expect_equal(sort(unique(g$net_size)), c(15, 25))
expect_equal(sort(unique(g$n)), c(5, 20))
expect_true(all(g$power >= 0 & g$power <= 1))

# More networks mean more power and smaller standard errors, at every size.
for (s in c(15, 25)) {
  gs <- g[g$net_size == s, ]
  expect_true(gs$power[gs$n == 20] > gs$power[gs$n == 5])
  expect_true(gs$se[gs$n == 20] < gs$se[gs$n == 5])
}

# A mistake in the design is reported before any simulation.
expect_error(pow_grid(~ 1 * nodematch('gender'), n = 5, net_sizes = 15),
             "design formula")
expect_error(pow_grid(1 ~ 1 * nodematch('gender'), n = 5, net_sizes = 15),
             "pow_net_prior")
