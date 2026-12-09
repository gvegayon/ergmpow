# Generated using AI (Claude). Not yet reviewed by a human.
#
# de la Haye, Robins, Mohr & Wilson (2010) for `pow_studies`, sourced by
# data-raw/pow_studies.R. The paper fits one ERGM (PNet) per friendship
# network: three school year groups, each split into boys' and girls'
# networks of same-sex ties, so six directed networks. The data are not
# public; sizes and mean out-degrees come from Table 1, structural estimates
# from Table 4, and the friend-similarity estimates from the preliminary
# models of Table 5, the only ones that report every behavior in every
# network (the final models keep only the significant ones).
#
# PNet's structural terms map to ergm's at lambda = 2, PNet's default (the
# paper does not give lambda):
#
# - transitive closure (AKT-T) is dgwesp(log(2), type = "OTP") and multiple
#   connectivity (A2P-T) is dgwdsp(log(2), type = "OTP"), on the same scale;
# - popularity and expansiveness (alternating k-in- and k-out-stars) are
#   lambda * (edges - gwidegree) and lambda * (edges - gwodegree) at decay
#   log(2), so the ergm coefficient is -2 times PNet's (the edges part drops
#   out, as the models condition on the number of ties).
#
# Defines `delahaye2010_m1` to `delahaye2010_m3` (boys) and
# `delahaye2010_f1` to `delahaye2010_f3` (girls).

# Table 1, and Table 4's structural estimates (final models).
networks <- data.frame(
  id      = c("m1", "m2", "m3", "f1", "f2", "f3"),
  sex     = rep(c("boys", "girls"), each = 3),
  network = rep(1:3, 2),
  school  = rep(c(1, 2, 2), 2),
  year    = rep(c(8, 8, 9), 2),
  size    = c(90, 57, 55, 74, 51, 58),
  outdeg  = c(5.2, 5.7, 6.2, 5.1, 5.0, 5.4),
  recip   = c(1.77, 2.05, 2.56, 2.60, 2.06, 2.85),
  pop     = c(-0.76, -0.06, -1.11, -1.11, -0.47, -1.40),
  expans  = c(-0.68, -0.99, -0.59, -0.59, -0.56, -0.45),
  akt     = c(1.63, 1.01, 1.33, 1.75, 0.94, 0.98),
  a2p     = c(-0.14, -0.16, -0.10, -0.10, -0.22, -0.25)
)

# Table 5, preliminary models: absolute difference of each standardized
# behavior, one column per network (in the order of `networks`), and whether
# the paper marks it significant (|t| > 2).
behaviors <- list(
  food      = list(
    label = "high-calorie food",
    est   = c(-0.093, -0.119, 0.119, -0.038, -0.053, 0.006),
    se    = c(0.040, 0.045, 0.061, 0.050, 0.065, 0.064),
    sig   = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE)
  ),
  org_pa    = list(
    label = "organized physical activity",
    est   = c(-0.089, -0.033, -0.105, -0.053, 0.008, -0.098),
    se    = c(0.039, 0.045, 0.039, 0.039, 0.056, 0.035),
    sig   = c(TRUE, FALSE, TRUE, FALSE, FALSE, TRUE)
  ),
  nonorg_pa = list(
    label = "non-organized physical activity",
    est   = c(-0.015, -0.030, -0.055, -0.055, 0.019, -0.064),
    se    = c(0.035, 0.042, 0.043, 0.038, 0.061, 0.050),
    sig   = rep(FALSE, 6)
  ),
  tv        = list(
    label = "TV/movie watching",
    est   = c(0.015, -0.041, -0.033, -0.046, -0.048, 0.047),
    se    = c(0.039, 0.045, 0.040, 0.038, 0.050, 0.054),
    sig   = rep(FALSE, 6)
  ),
  screen    = list(
    label = "other screen activities",
    est   = c(-0.007, -0.092, -0.048, -0.093, -0.128, -0.088),
    se    = c(0.043, 0.046, 0.039, 0.053, 0.059, 0.038),
    sig   = c(FALSE, TRUE, FALSE, FALSE, TRUE, TRUE)
  )
)

# The network's prior: its size and mean out-degree, and each behavior
# standardized, drawn independently of the others.
delahaye_prior <- function(net) {
  f <- function(x) stats::as.formula(x, env = globalenv())
  nodes <- lapply(names(behaviors), function(b) {
    f(bquote(node(.(b)) ~ normal(0, 1)))
  })
  do.call(pow_net_prior, c(
    list(
      f(bquote(size ~ .(net$size))),
      f(bquote(mean_degree ~ .(net$outdeg)))
    ),
    nodes,
    list(directed = TRUE, conditional = TRUE)
  ))
}

# The structural terms of Table 4 on ergm's scale, with each behavior's
# sender and receiver at 0 (not reported) and its absolute difference from
# the preliminary model of network `j`.
delahaye_spec <- function(net, j) {
  structural <- sprintf(
    paste(
      "%s * mutual + %s * gwidegree(log(2), fixed = TRUE) +",
      "%s * gwodegree(log(2), fixed = TRUE) +",
      "%s * dgwesp(log(2), fixed = TRUE, type = 'OTP') +",
      "%s * dgwdsp(log(2), fixed = TRUE, type = 'OTP')"
    ),
    net$recip, -2 * net$pop, -2 * net$expans, net$akt, net$a2p
  )
  nodal <- vapply(names(behaviors), function(b) {
    sprintf(
      "0 * nodeocov('%s') + 0 * nodeicov('%s') + %s * absdiff('%s')",
      b, b, behaviors[[b]]$est[j], b
    )
  }, character(1))
  stats::as.formula(
    paste("~", paste(c(structural, nodal), collapse = " + ")),
    env = globalenv()
  )
}

delahaye_effects <- function(j) {
  do.call(effects, lapply(names(behaviors), function(b) {
    x <- behaviors[[b]]
    list(
      effect     = paste("Similar", x$label),
      hypothesis = paste("Friends are similar in", x$label),
      observed   = sprintf("%.3f (%.3f)", x$est[j], x$se[j]),
      result     = if (x$sig[j]) "significant" else "null",
      term       = paste0("absdiff.", b),
      n          = 1,
      estimate   = x$est[j],
      se         = x$se[j]
    )
  }))
}

delahaye <- list(
  citation    = "de la Haye, Robins, Mohr & Wilson (2010)",
  journal     = "Social Networks",
  doi         = "10.1016/j.socnet.2009.09.001",
  data        = "Not public.",
  note        = paste(
    "Similarity is the absolute difference of a standardized behavior; a",
    "negative estimate means friends are alike. The paper reads the nulls",
    "for non-organized physical activity and TV/movies as evidence that",
    "these behaviors are not bases of friendship."
  ),
  assumptions = c(
    paste(
      "The preliminary models fit each behavior on its own; here the five",
      "are in one model, with behaviors drawn independently of each other."
    ),
    paste(
      "Structural estimates are from the final models (Table 4); the",
      "preliminary ones are not reported. Senders and receivers at 0."
    ),
    paste(
      "PNet's alternating k-stars and k-triangles at lambda = 2, PNet's",
      "default, mapped to ergm's GW terms at decay log(2)."
    ),
    "Behaviors standardized and normal; BMI terms left out.",
    "Conditional on the number of ties, as the paper fixed density."
  )
)

for (j in seq_len(nrow(networks))) {
  net <- networks[j, ]
  study <- do.call(pow_study, c(delahaye, list(
    label   = sprintf("%s, network %d", net$sex, net$network),
    design  = sprintf(
      paste(
        "Directed friendship ties among the %s of school %d, year %d",
        "(same-sex ties only): %d students, mean out-degree %.1f."
      ),
      net$sex, net$school, net$year, net$size, net$outdeg
    ),
    prior   = delahaye_prior(net),
    spec    = delahaye_spec(net, j),
    effects = delahaye_effects(j)
  )))
  assign(paste0("delahaye2010_", net$id), study)
}

rm(networks, behaviors, delahaye_prior, delahaye_spec, delahaye_effects,
   delahaye, j, net, study)
