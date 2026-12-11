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
  pow_net_prior(size ~ n, mean_degree ~ 3)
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

# ---- fixed values ----------------------------------------------------------------
#
# Plain values are used as given: one for every network, or one per network,
# and every network drawn uses one network's values together.

# Four networks of known size and edge count, with an attribute drawn as usual.
obs <- pow_net_prior(
  size           ~ c(25, 40, 32, 18),
  edges          ~ c(60, 110, 85, 30),
  node('gender') ~ bernoulli(0.5),
  conditional    = TRUE
)
expect_true(any(grepl("size +~ c\\(25, 40, 32, 18\\)", capture.output(obs))))
onets <- pow_sim_networks(
  obs,
  pow_spec(~ 0.5 * nodematch('gender')),
  n_networks = 8
)
sz <- vapply(onets, network::network.size, numeric(1))
ed <- vapply(onets, network::network.edgecount, numeric(1))
# Every network appears twice in eight draws, with its own edge count.
expect_equal(sort(sz), sort(rep(c(25, 40, 32, 18), 2)))
expect_equal(ed, c(`25` = 60, `40` = 110, `32` = 85, `18` = 30)[as.character(sz)],
             check.attributes = FALSE)

# One network with fixed attributes, given as bare vectors: the size comes from
# them, and every simulated network carries them unchanged and paired.
party    <- c(0, 0, 0, 1, 1, 1, 1, 0)
ideology <- c(-0.4, -0.5, -0.2, 0.5, 0.4, 0.6, 0.3, -0.1)
fixed <- pow_net_prior(
  mean_degree      ~ 3,
  node('party')    ~ party,
  node('ideology') ~ ideology
)
expect_true(any(grepl("one value per node: 1 network of 8 nodes",
                      capture.output(fixed))))
fspec <- pow_spec(~ 0.5 * nodematch('party') + -1 * absdiff('ideology'))
fnets <- pow_sim_networks(fixed, fspec, n_networks = 3)
for (net in fnets) {
  expect_equal(network::network.size(net), 8L)
  expect_equal(network::get.vertex.attribute(net, "party"), party)
  expect_equal(network::get.vertex.attribute(net, "ideology"), ideology)
}
# Several networks of fixed attributes, as a list, one vector per network.
two <- pow_net_prior(
  mean_degree ~ 2,
  node('g')   ~ list(c(0, 1, 0, 1, 1), c(1, 1, 0, 0, 0, 1)),
  conditional = FALSE
)
expect_equal(sort(unique(vapply(
  pow_sim_networks(two, pow_spec(~ 0.3 * nodematch('g')), n_networks = 2),
  network::network.size,
  numeric(1)
))), c(5, 6))

# Errors a user can act on.
expect_error(pow_net_prior(size ~ 4, mean_degree ~ 1), "at least 5 nodes")
expect_error(
  pow_net_prior(size ~ uniform(5, 10), mean_degree ~ 1, node('x') ~ party),
  "cannot be a distribution"
)
expect_error(
  pow_net_prior(size ~ 9, mean_degree ~ 1, node('x') ~ party),
  "8 values for network 1, which has 9 nodes"
)
expect_error(
  pow_net_prior(size ~ c(10, 12), mean_degree ~ c(2, 3, 4), conditional = TRUE),
  "same networks"
)
expect_error(pow_net_prior(size ~ c(10, 12), mean_degree ~ c(2, 3)),
             "conditional = TRUE")
# A single value applies to every network, or every node, alongside values
# given per network.
mixed <- pow_net_prior(
  size        ~ c(10, 12),
  mean_degree ~ 2,
  node('x')   ~ 1,
  conditional = TRUE
)
mnets <- pow_sim_networks(mixed, pow_spec(~ 0.3 * nodecov('x')), n_networks = 2)
expect_equal(sort(vapply(mnets, network::network.size, numeric(1))), c(10, 12))
expect_true(all(network::get.vertex.attribute(mnets[[1]], "x") == 1))
# constant(), from 0.1.0, still works but says it is deprecated.
expect_warning(
  cp <- pow_net_prior(size ~ constant(30), mean_degree ~ 3),
  "deprecated"
)
expect_equal(cp$size$args$value, 30)
expect_error(
  pow_net_prior(size ~ uniform(10, 20), edges ~ c(20, 30), conditional = TRUE),
  "known sizes"
)
expect_error(
  pow_grid(fixed ~ 0.5 * nodematch('party'), n = 1:5, net_sizes = 10),
  "one per node"
)

# The power calculation runs on known networks like on any prior.
oc <- pow_calc(
  obs ~ 0.5 * nodematch('gender'),
  pow      = 0.8,
  n_setups = 8L,
  n_draws  = 15L,
  burnin   = 5000L
)
expect_true(is.finite(oc$n) && oc$n >= 1)
