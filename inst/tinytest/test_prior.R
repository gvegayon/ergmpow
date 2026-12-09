# Generated using AI (Claude). Not yet reviewed by a human.

set.seed(20260911)

# ---- construction -----------------------------------------------------------

p <- pow_net_prior(
  size           ~ uniform(20, 100),
  mean_degree    ~ uniform(2, 6),
  node('gender') ~ bernoulli(p = 0.5),
  conditional    = TRUE
)

expect_inherits(p, "pow_net_prior")
expect_false(p$directed)
expect_equal(names(p$nodes), "gender")
expect_equal(p$size$name, "uniform")

# The README uses binomial(n = 2, p = 0.5); it must parse and not collide with
# stats::binomial(), which would otherwise be found on the search path.
p2 <- pow_net_prior(
  size           ~ uniform(10, 50),
  mean_degree    ~ gamma(shape = 8, rate = 2),
  node('gender') ~ binomial(n = 2, p = 0.5),
  node('age')    ~ normal(mean = 30, sd = 5),
  directed = TRUE, conditional = TRUE
)
expect_true(p2$directed)
expect_equal(sort(names(p2$nodes)), c("age", "gender"))
expect_equal(p2$mean_degree$name, "gamma")

# ---- the two modes ------------------------------------------------------------

# The regular ERGM is the default: one target mean degree, and the size
# adjustment of Krivitsky, Handcock and Morris unless another is given.
reg <- pow_net_prior(size ~ uniform(20, 100), mean_degree ~ 3)
expect_equal(reg$edges_logn, -1)
expect_equal(pow_net_prior(size ~ 20, mean_degree ~ 3, edges_logn ~ 0)$edges_logn, 0)
expect_true(any(grepl("regular ERGM", capture.output(print(reg)))))
# A mean-degree distribution needs the conditional ERGM, and the error says so.
expect_error(pow_net_prior(size ~ 20, mean_degree ~ uniform(2, 4)),
             "conditional = TRUE")
# The conditional ERGM has no edges coefficient to adjust.
expect_null(p$edges_logn)
expect_true(any(grepl("conditional", capture.output(print(p)))))
expect_error(pow_net_prior(size ~ 20, mean_degree ~ 3, edges_logn ~ -1,
                           conditional = TRUE), "edges_logn")

# ---- validation -------------------------------------------------------------

expect_error(pow_net_prior(), "at least")
expect_error(pow_net_prior(size ~ uniform(1, 2)), "mean_degree")
expect_error(pow_net_prior(mean_degree ~ uniform(0, 1)), "size")

# One-sided formula.
expect_error(
  pow_net_prior(size ~ uniform(10, 20), ~uniform(0, 1)),
  "two-sided"
)
# Not a formula at all.
expect_error(
  pow_net_prior(size ~ uniform(10, 20), mean_degree = 3),
  "formulas"
)
# Unknown distribution: must name what is available rather than failing opaquely.
expect_error(
  pow_net_prior(size ~ uniform(10, 20), mean_degree ~ wishart(3)),
  "Available distributions"
)
# Unsupported left-hand side.
expect_error(
  pow_net_prior(size ~ uniform(10, 20), mean_degree ~ uniform(0, 1),
                edge('x') ~ normal(0, 1)),
  "Unsupported left-hand side"
)
# node() needs a literal name.
expect_error(
  pow_net_prior(size ~ uniform(10, 20), mean_degree ~ uniform(0, 1),
                node(gender) ~ normal(0, 1)),
  "single attribute name"
)

# Arithmetic and c() work inside a prior, so negative means, ratios and
# categorical probabilities can be written naturally...
expect_silent(pow_net_prior(
  size           ~ uniform(10 + 10, 40),
  mean_degree    ~ uniform(10 / 4, 3 * 2),
  node('score')  ~ normal(-1, 2),
  node('group')  ~ categorical(c(0.5, 0.3, 0.2)),
  conditional    = TRUE
))
# ...but nothing else does: arbitrary functions are still not found.
expect_error(
  pow_net_prior(size ~ uniform(10, 20), mean_degree ~ uniform(0, sqrt(1))),
  "Could not evaluate"
)

# Variables come from where the formula is written, so priors can be built in
# a simulation loop or inside a function; functions are still restricted.
n_min <- 30
pars <- list(n_max = 60, k = c(2, 4))
attr_name <- "gender"
p3 <- pow_net_prior(
  size            ~ uniform(n_min, pars$n_max),
  mean_degree     ~ uniform(pars$k[1], pars[["k"]][2]),
  node(attr_name) ~ bernoulli(p = 0.5),
  conditional     = TRUE
)
expect_equal(p3$size$args, list(min = 30, max = 60))
expect_equal(p3$mean_degree$args, list(min = 2, max = 4))
expect_equal(names(p3$nodes), "gender")

make_prior <- function(n) {
  pow_net_prior(size ~ constant(n), mean_degree ~ 3)
}
expect_equal(make_prior(40)$size$args$value, 40)

# A variable named like a distribution parameter does not leak into the DSL.
min <- 1000
expect_equal(pow_net_prior(size ~ uniform(min = 10, max = 20),
                           mean_degree ~ 3)$size$args$min, 10)
rm(min)

# A variable holding NULL is passed as NULL, not dropped from the call:
# `weights[idx]` is empty and must fail, and `c(optional, 20)` is just 20.
idx <- NULL
weights <- c(0.25, 0.75)
expect_error(
  pow_net_prior(size ~ 20, mean_degree ~ 3,
                node('group') ~ categorical(weights[idx])),
  "Could not evaluate"
)
optional <- NULL
expect_equal(pow_net_prior(size ~ uniform(c(optional, 20), 30),
                           mean_degree ~ 3)$size$args$min, 20)

# Undefined variables say so.
expect_error(
  pow_net_prior(size ~ uniform(10, no_such_var), mean_degree ~ 3),
  "no_such_var"
)

# Density is no longer a prior: the error says what to use instead and how to
# convert.
expect_error(
  pow_net_prior(size ~ uniform(10, 20), density ~ uniform(0.1, 0.2)),
  "mean_degree ~.*d \\* \\(N - 1\\)"
)

# The drawing helpers (pow_draw_sizes(), pow_draw_edges(), pow_draw_attrs())
# are internal machinery covered through pow_sim_networks() -- per AGENTS.md,
# they are not tested directly here.

# ---- printing ---------------------------------------------------------------

out <- capture.output(print(p))
expect_true(any(grepl("undirected", out)))
expect_true(any(grepl("gender", out)))
