# Generated using AI (Claude). Not yet reviewed by a human.

set.seed(20260911)

# ---- construction -----------------------------------------------------------

p <- pow_net_prior(
  size           ~ uniform(20, 100),
  density        ~ uniform(0.05, 0.2),
  node('gender') ~ bernoulli(p = 0.5)
)

expect_inherits(p, "pow_net_prior")
expect_false(p$directed)
expect_equal(names(p$nodes), "gender")
expect_equal(p$size$name, "uniform")

# The README uses binomial(n = 2, p = 0.5); it must parse and not collide with
# stats::binomial(), which would otherwise be found on the search path.
p2 <- pow_net_prior(
  size           ~ uniform(10, 50),
  density        ~ beta(2, 8),
  node('gender') ~ binomial(n = 2, p = 0.5),
  node('age')    ~ normal(mean = 30, sd = 5),
  directed = TRUE
)
expect_true(p2$directed)
expect_equal(sort(names(p2$nodes)), c("age", "gender"))
expect_equal(p2$density$name, "beta")

# ---- validation -------------------------------------------------------------

expect_error(pow_net_prior(), "at least")
expect_error(pow_net_prior(size ~ uniform(1, 2)), "density")
expect_error(pow_net_prior(density ~ uniform(0, 1)), "size")

# One-sided formula.
expect_error(
  pow_net_prior(size ~ uniform(10, 20), ~uniform(0, 1)),
  "two-sided"
)
# Not a formula at all.
expect_error(
  pow_net_prior(size ~ uniform(10, 20), density = 0.5),
  "formulas"
)
# Unknown distribution: must name what is available rather than failing opaquely.
expect_error(
  pow_net_prior(size ~ uniform(10, 20), density ~ wishart(3)),
  "Available distributions"
)
# Unsupported left-hand side.
expect_error(
  pow_net_prior(size ~ uniform(10, 20), density ~ uniform(0, 1),
                edge('x') ~ normal(0, 1)),
  "Unsupported left-hand side"
)
# node() needs a literal name.
expect_error(
  pow_net_prior(size ~ uniform(10, 20), density ~ uniform(0, 1),
                node(gender) ~ normal(0, 1)),
  "single attribute name"
)

# Arithmetic and c() work inside a prior, so negative means, ratios and
# categorical probabilities can be written naturally...
expect_silent(pow_net_prior(
  size           ~ uniform(10 + 10, 40),
  density        ~ uniform(1 / 10, 1 / 5),
  node('score')  ~ normal(-1, 2),
  node('group')  ~ categorical(c(0.5, 0.3, 0.2))
))
# ...but nothing else does: arbitrary functions are still not found.
expect_error(
  pow_net_prior(size ~ uniform(10, 20), density ~ uniform(0, sqrt(1))),
  "Could not evaluate"
)

# The drawing helpers (pow_draw_sizes(), pow_draw_density(), pow_draw_attrs())
# are internal machinery with no exported caller yet -- per AGENTS.md, they are
# not tested directly here. They will be covered once pow_sim_networks() lands
# and calls them.

# ---- printing ---------------------------------------------------------------

out <- capture.output(print(p))
expect_true(any(grepl("undirected", out)))
expect_true(any(grepl("gender", out)))
