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

# ---- drawing ----------------------------------------------------------------

sizes <- ergmpow:::pow_draw_sizes(p, 200)
expect_true(is.integer(sizes))
expect_equal(length(sizes), 200L)
expect_true(all(sizes >= 20L & sizes <= 100L))

# Sizes are floored at 5 even when the prior would allow smaller: an ERGM on 2
# nodes is not estimable and must not reach the simulator.
tiny <- pow_net_prior(size ~ uniform(1, 2), density ~ uniform(0.1, 0.2))
expect_true(all(ergmpow:::pow_draw_sizes(tiny, 50) >= 5L))

# Densities stay strictly inside (0, 1) even for a prior that touches the edges.
extreme <- pow_net_prior(size ~ uniform(10, 20), density ~ uniform(0, 1))
d <- ergmpow:::pow_draw_density(extreme, 500)
expect_true(all(d > 0 & d < 1))

a <- ergmpow:::pow_draw_attrs(p, 30)
expect_equal(names(a), "gender")
expect_equal(length(a$gender), 30L)
expect_true(all(a$gender %in% c(0L, 1L)))

# A prior with no attributes yields an empty list, not NULL.
noattr <- pow_net_prior(size ~ uniform(10, 20), density ~ uniform(0.1, 0.2))
expect_equal(length(ergmpow:::pow_draw_attrs(noattr, 10)), 0L)

# ---- printing ---------------------------------------------------------------

out <- capture.output(print(p))
expect_true(any(grepl("undirected", out)))
expect_true(any(grepl("gender", out)))
