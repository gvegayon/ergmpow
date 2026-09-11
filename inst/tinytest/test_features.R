# Generated using AI (Claude). Not yet reviewed by a human.
#
# Probes are checked against hand-computable graphs rather than only for shape:
# a feature that is silently wrong would corrupt every downstream power
# estimate without ever failing a dimension check.

probes <- ergmpow:::pow_net_probes
mknet <- function(el, n, directed = FALSE, attrs = NULL) {
  net <- network::network.initialize(n, directed = directed)
  if (nrow(el)) net <- network::add.edges(net, as.list(el[, 1]), as.list(el[, 2]))
  for (nm in names(attrs)) net <- network::set.vertex.attribute(net, nm, attrs[[nm]])
  net
}

# ---- complete graph K5 ------------------------------------------------------

K5 <- mknet(t(combn(5, 2)), 5)
p <- probes(K5)

expect_equal(unname(p["n"]), 5)
expect_equal(unname(p["density"]), 1)
expect_equal(unname(p["deg_mean"]), 4)
expect_equal(unname(p["deg_sd"]), 0)
expect_equal(unname(p["deg_cv"]), 0)
expect_equal(unname(p["deg_max_rel"]), 1)
expect_equal(unname(p["frac_isolates"]), 0)
# choose(5,3) = 10 triangles, and every possible triple is one.
expect_equal(unname(p["triangle_rel"]), 1)
expect_equal(unname(p["transitivity"]), 1)
# In K5 every edge's endpoints share the other 3 nodes.
expect_equal(unname(p["esp_mean"]), 3)
expect_equal(unname(p["esp_sd"]), 0)
expect_equal(unname(p["dsp_mean"]), 3)
expect_equal(unname(p["frac_dyads_shared"]), 1)
expect_equal(unname(p["directed"]), 0)

# ---- triangle ---------------------------------------------------------------

K3 <- mknet(t(combn(3, 2)), 3)
p3 <- probes(K3)
expect_equal(unname(p3["transitivity"]), 1)
expect_equal(unname(p3["esp_mean"]), 1)   # each edge shares the third node

# ---- star -------------------------------------------------------------------

star <- mknet(cbind(rep(1, 4), 2:5), 5)
ps <- probes(star)
expect_equal(unname(ps["deg_mean"]), 8 / 5)          # degrees 4,1,1,1,1
expect_equal(unname(ps["deg_max_rel"]), 1)
expect_equal(unname(ps["triangle_rel"]), 0)
expect_equal(unname(ps["transitivity"]), 0)
# A star is perfectly disassortative: every edge joins the hub to a leaf.
expect_equal(unname(ps["deg_assort"]), -1)
# Leaves share the hub, so all leaf pairs have exactly one shared partner.
expect_equal(unname(ps["esp_mean"]), 0)              # hub-leaf edges share nobody

# ---- empty graph ------------------------------------------------------------

# Must degrade to zeros, never NaN: division by zero here would poison the
# whole feature matrix and only surface as a training failure much later.
pe <- probes(network::network.initialize(10))
expect_true(all(is.finite(pe)))
expect_equal(unname(pe["density"]), 0)
expect_equal(unname(pe["frac_isolates"]), 1)
expect_equal(unname(pe["transitivity"]), 0)
expect_equal(unname(pe["deg_cv"]), 0)

# ---- homophily --------------------------------------------------------------

# Two disjoint same-attribute edges: every edge is matched.
homo <- mknet(cbind(c(1, 3), c(2, 4)), 4, attrs = list(g = c(0, 0, 1, 1)))
ph <- probes(homo, "g")
expect_equal(unname(ph["homophily_obs"]), 1)
# Random mixing on a 50/50 split would match half the time.
expect_equal(unname(ph["homophily_excess"]), 0.5)

# Every edge crosses the attribute.
hetero <- mknet(cbind(c(1, 3), c(2, 4)), 4, attrs = list(g = c(0, 1, 0, 1)))
expect_equal(unname(probes(hetero, "g")["homophily_obs"]), 0)

# A missing or unnamed attribute yields zeros rather than an error, so a prior
# without attributes still produces a full-width vector.
expect_equal(unname(probes(homo, "nonexistent")["homophily_obs"]), 0)
expect_equal(unname(probes(homo, NULL)["homophily_obs"]), 0)

# ---- directed ---------------------------------------------------------------

recip <- mknet(rbind(c(1, 2), c(2, 1)), 3, directed = TRUE)
pr <- probes(recip)
expect_equal(unname(pr["directed"]), 1)
expect_equal(unname(pr["reciprocity"]), 1)
# Directed density counts ordered pairs: 2 edges out of 3*2 = 6.
expect_equal(unname(pr["density"]), 2 / 6)

asym <- mknet(rbind(c(1, 2), c(2, 3)), 3, directed = TRUE)
expect_equal(unname(probes(asym)["reciprocity"]), 0)

# Undirected networks report zero reciprocity rather than NA.
expect_equal(unname(probes(K5)["reciprocity"]), 0)

# ---- fixed width across directedness ----------------------------------------

# One trained model must cover both regimes, which requires identical feature
# widths and identical names.
expect_equal(length(probes(K5)), length(probes(recip)))
expect_equal(names(probes(K5)), names(probes(recip)))
expect_equal(names(probes(K5)), ergmpow:::POW_PROBE_NAMES)

# ---- pow_features -----------------------------------------------------------

f <- pow_features(list(K5, K3, star), attr_name = NULL)
expect_equal(dim(f), c(3L, length(ergmpow:::POW_PROBE_NAMES)))
expect_equal(colnames(f), ergmpow:::POW_PROBE_NAMES)
expect_true(all(is.finite(f)))
expect_equal(unname(f[1, "density"]), 1)

# ---- pooling ----------------------------------------------------------------

pooled <- ergmpow:::pow_pool_features(f)
expect_equal(length(pooled), 4L * ncol(f))
expect_true(all(is.finite(pooled)))
expect_equal(unname(pooled[["mean_density"]]), mean(f[, "density"]))
expect_equal(unname(pooled[["max_density"]]), 1)

# Pooling must be permutation invariant: a sample of networks has no order, and
# a pooled representation that depended on one would be learning noise.
shuffled <- ergmpow:::pow_pool_features(pow_features(list(star, K5, K3)))
expect_equal(pooled, shuffled)

# A single network must still pool, with zero spread rather than NA.
one <- ergmpow:::pow_pool_features(pow_features(list(K5)))
expect_true(all(is.finite(one)))
expect_equal(unname(one[["sd_density"]]), 0)
