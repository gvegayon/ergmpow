# Generated using AI (Claude). Not yet reviewed by a human.
#
# Snijders, Pattison, Robins & Handcock (2006) for `pow_studies`, sourced by
# data-raw/pow_studies.R. The paper's application is Lazega's law firm: the
# collaboration ties among its 36 partners, kept when both partners report
# them. The network and the partners' attributes are public in the `sand`
# package (`lazega`), so the prior's size, mean degree and attribute shares
# are read off it here.
#
# The paper fit Model 2 of its Table 1 in SIENA, which sums the similarity
# statistics over ordered pairs: each tie counts twice, so the published
# coefficients and standard errors of Same practice, Same gender and Same
# office are half of ergm's nodematch() (the t-ratios agree). Refitting
# Model 2 with ergm on these data gives 0.766 (0.196), 0.714 (0.236) and
# 1.141 (0.196) for the three, against the published 0.382 (0.095),
# 0.354 (0.116) and 0.567 (0.103); seniority, corporate practice and the
# alternating k-triangles agree on both scales. The spec below doubles the
# three homophily coefficients.
#
# Defines `snijders2006`.

utils::data("lazega", package = "sand", envir = environment())
lazega <- igraph::upgrade_graph(lazega)

# Attribute codes in `lazega`: Gender 1 man, 2 woman; Office 1 Boston,
# 2 Hartford, 3 Providence; Practice 1 litigation, 2 corporate; Seniority the
# rank of entry into the firm, 1 to 36.
lazega_profile <- function(g) {
  n   <- igraph::vcount(g)
  att <- function(a) igraph::vertex_attr(g, a)
  list(
    size        = n,
    mean_degree = round(2 * igraph::ecount(g) / n, 2),
    seniority   = range(att("Seniority")),
    corporate   = round(mean(att("Practice") == 2), 3),
    women       = round(mean(att("Gender") == 2), 3),
    office      = round(as.vector(table(factor(att("Office"), 1:3))) / n, 3)
  )
}

p <- lazega_profile(lazega)

f <- function(x) stats::as.formula(x, env = globalenv())

# Model 2 of Table 1 on ergm's scale: the three homophily coefficients are
# twice the published ones (see above).
snijders2006 <- pow_study(
  citation    = "Snijders, Pattison, Robins & Handcock (2006)",
  journal     = "Sociological Methodology",
  doi         = "10.1111/j.1467-9531.2006.00176.x",
  design      = paste(
    sprintf(
      "Collaboration among the %d partners of a law firm (Lazega),", p$size
    ),
    "undirected (both partners report the tie),",
    sprintf("mean degree %.2f, conditional on the number of ties.",
            p$mean_degree)
  ),
  data        = "Public: Lazega's lawyers, the sand package's `lazega`.",
  note        = paste(
    "Model 2 of Table 1. Alternating k-triangles at lambda = 3 equal GWESP at",
    "decay log(3). SIENA sums the similarity effects over ordered pairs, so",
    "the paper's homophily coefficients and standard errors are half of",
    "ergm's nodematch(); `estimate` and `se` are on ergm's scale (refit with",
    "ergm on the same data), `observed` is as published."
  ),
  assumptions = c(
    paste(
      "Size, mean degree and the shares of corporate lawyers, women and each",
      "office are those of the firm's partners."
    ),
    sprintf(
      "Seniority uniform over the ranks %d-%d, as the ranks are.",
      p$seniority[1], p$seniority[2]
    ),
    paste(
      "Attributes drawn independently of each other, so the correlation of",
      "seniority, practice, gender and office in the firm is lost."
    )
  ),
  prior       = pow_net_prior(
    f(bquote(size ~ .(p$size))),
    f(bquote(mean_degree ~ .(p$mean_degree))),
    f(bquote(node("seniority") ~ uniform(.(p$seniority[1]),
                                         .(p$seniority[2])))),
    f(bquote(node("practice") ~ bernoulli(.(p$corporate)))),
    f(bquote(node("gender") ~ bernoulli(.(p$women)))),
    f(bquote(node("office") ~ categorical(.(p$office)))),
    conditional = TRUE
  ),
  spec        = ~ 0.024 * nodecov("seniority") +
    0.373 * nodefactor("practice", levels = I(1)) +
    0.764 * nodematch("practice") +
    0.708 * nodematch("gender") +
    1.134 * nodematch("office") +
    0.610 * gwesp(log(3), fixed = TRUE),
  effects     = effects(
    list(
      effect     = "Same office",
      hypothesis = "Partners in the same office collaborate",
      observed   = "0.567 (0.103)", result = "significant",
      term       = "nodematch.office", n = 1,
      estimate   = 1.134, se = 0.206
    ),
    list(
      effect     = "Same practice",
      hypothesis = "Partners in the same practice collaborate",
      observed   = "0.382 (0.095)", result = "significant",
      term       = "nodematch.practice", n = 1,
      estimate   = 0.764, se = 0.190
    ),
    list(
      effect     = "Same gender",
      hypothesis = "Partners of the same gender collaborate",
      observed   = "0.354 (0.116)", result = "significant",
      term       = "nodematch.gender", n = 1,
      estimate   = 0.708, se = 0.232
    ),
    list(
      effect     = "Corporate practice",
      hypothesis = "Corporate lawyers collaborate more",
      observed   = "0.373 (0.109)", result = "significant",
      term       = "nodefactor.practice.1", n = 1,
      estimate   = 0.373, se = 0.109
    ),
    list(
      effect     = "Seniority",
      hypothesis = "Seniority affects collaboration",
      observed   = "0.024 (0.006)", result = "significant",
      term       = "nodecov.seniority", n = 1,
      estimate   = 0.024, se = 0.006
    )
  )
)

rm(lazega, lazega_profile, p, f)
