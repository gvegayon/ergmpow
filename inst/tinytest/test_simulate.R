# Generated using AI (Claude). Not yet reviewed by a human.

set.seed(4242)

# ---- per-network edges coefficients -----------------------------------------

sizes <- c(20L, 40L, 80L)
cf <- ergmpow:::pow_edges_coef(sizes, theta_edges = -2, theta_logn = 0)
expect_equal(cf, rep(-2, 3))                    # no size effect -> constant

cf2 <- ergmpow:::pow_edges_coef(sizes, theta_edges = -2, theta_logn = -0.5)
expect_true(all(diff(cf2) < 0))                 # bigger networks, sparser

# Centring means the average-size network sits at theta_edges exactly.
expect_equal(mean(cf2), -2)

# ---- random graph with an exact edge count ----------------------------------

g <- ergmpow:::pow_random_graph(30, 50, directed = FALSE,
                                attrs = list(gender = rbinom(30, 1, 0.5)))
expect_equal(network::network.size(g), 30L)
expect_equal(network::network.edgecount(g), 50L)
expect_false(network::is.directed(g))
expect_equal(length(network::get.vertex.attribute(g, "gender")), 30L)

gd <- ergmpow:::pow_random_graph(20, 40, directed = TRUE)
expect_true(network::is.directed(gd))
expect_equal(network::network.edgecount(gd), 40L)

# Empty and complete graphs are never produced: both make every term degenerate.
expect_true(network::network.edgecount(ergmpow:::pow_random_graph(10, 0)) >= 1L)
expect_true(network::network.edgecount(ergmpow:::pow_random_graph(10, 10000)) < 45L)

# ---- degeneracy detection ---------------------------------------------------

expect_true(ergmpow:::pow_is_degenerate(network::network.initialize(30)))   # empty
expect_false(ergmpow:::pow_is_degenerate(ergmpow:::pow_random_graph(30, 60)))
# A near-complete graph is rejected on density.
expect_true(ergmpow:::pow_is_degenerate(ergmpow:::pow_random_graph(20, 180)))

# ---- coefficient name mapping -----------------------------------------------

# These are the literal names ergm.multi produces; verified against a real fit.
nms <- c("N(1)~edges", "N(I(log(n) - mean(log(n))))~edges",
         "N(1)~gwesp.fixed.0.5", "N(1)~gwdsp.fixed.0.5",
         "N(1)~nodematch.gender", "N(1)~kstar2", "N(1)~kstar3", "N(1)~mutual")
expect_equal(
  ergmpow:::pow_map_coef_names(nms),
  c("edges", "edges_logn", "gwesp", "gwdsp", "nodematch", "kstar2", "kstar3", "mutual")
)
# The size adjustment must be recognised before the prefix strip: its lm part
# contains parentheses of its own.
expect_equal(ergmpow:::pow_map_coef_names("N(I(log(n) - mean(log(n))))~edges"), "edges_logn")
expect_true(is.na(ergmpow:::pow_map_coef_names("N(1)~triangle")))

# ---- Wald test --------------------------------------------------------------

spec <- ergmpow:::pow_parse_spec(
  quote(-2 * edges + 0.8 * nodematch('gender')), directed = FALSE)

tidy <- data.frame(key = c("edges", "nodematch"),
                   estimate = c(-2.1, 0.9), se = c(0.1, 0.1),
                   stringsAsFactors = FALSE)
w <- ergmpow:::pow_wald(tidy, spec)
expect_equal(w$truth, c(-2, 0.8))
expect_true(all(w$reject))
expect_true(all(w$covered))

# Significant but in the WRONG direction is not a success.
wrong <- ergmpow:::pow_wald(
  data.frame(key = "nodematch", estimate = -0.9, se = 0.1, stringsAsFactors = FALSE),
  spec)
expect_false(wrong$reject)

# Not significant.
ns <- ergmpow:::pow_wald(
  data.frame(key = "nodematch", estimate = 0.05, se = 0.5, stringsAsFactors = FALSE),
  spec)
expect_false(ns$reject)
expect_true(ns$covered)

# Under a true null the sign requirement is dropped, so the rejection rate is
# the nominal type-I error rather than zero. Without this, null calibration
# could never be tested.
null_spec <- ergmpow:::pow_parse_spec(
  quote(-2 * edges + 0 * nodematch('gender')), directed = FALSE)
pos <- ergmpow:::pow_wald(
  data.frame(key = "nodematch", estimate = 0.5, se = 0.1, stringsAsFactors = FALSE),
  null_spec)
neg <- ergmpow:::pow_wald(
  data.frame(key = "nodematch", estimate = -0.5, se = 0.1, stringsAsFactors = FALSE),
  null_spec)
expect_true(pos$reject)
expect_true(neg$reject)     # both tails count against a true null
