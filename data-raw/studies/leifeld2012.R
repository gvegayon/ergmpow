# Generated using AI (Claude). Not yet reviewed by a human.
#
# Leifeld & Schneider (2012) for `pow_studies`, sourced by
# data-raw/pow_studies.R. The data are public (btergm::chemnet, the paper's
# replication data), so the network size, mean out-degrees, actor types and
# the spread of preference similarity are computed here from them, exactly as
# the paper's replication script builds its networks. The effect sizes are the
# published estimates (Table 2 of the accepted manuscript); nothing is fitted.
#
# Defines `leifeld2012_m1` to `leifeld2012_m4`, one pow_study() per model.

utils::data(list = "chemnet", package = "btergm", envir = environment())

# Political exchange is `pol`; technical exchange is the confirmed network of
# the replication script (equation 1 of the paper).
pol <- as.matrix(pol)
sci <- as.matrix(scito) * t(as.matrix(scifrom))
n   <- nrow(pol)

# Mean out-degree: ties per actor.
degree_pol <- round(sum(pol) / n, 2)
degree_sci <- round(sum(sci) / n, 2)

# Actor types in the order the specifications use: governmental, scientific,
# interest group, and other (parties and international organizations), which
# no term separates.
type   <- c(gov = "gov", sci = "sci", ig = "ig", io = "other", par = "other")
type   <- factor(type[as.character(types[, 1])],
                 levels = c("gov", "sci", "ig", "other"))
shares <- round(as.vector(table(type)) / n, 3)

# Preference similarity is max(d) - d for the Euclidean distance d over six
# issue positions (equations 2-3). It is approximated by -absdiff() of a
# normal score, whose SD makes |difference| as spread out as d:
# SD(|X - Y|) = sqrt(2 (1 - 2 / pi)) SD(X).
d       <- as.vector(stats::dist(intpos))
pref_sd <- round(stats::sd(d) / sqrt(2 * (1 - 2 / pi)), 2)
ps_sd   <- round(stats::sd(d), 2)

# Preference similarity (PS) is the baseline from the literature (control C1),
# not one of the paper's hypotheses; its nulls with controls are the point of
# the paper ("preference similarity is absorbed by other factors").
leifeld <- list(
  citation    = "Leifeld & Schneider (2012)",
  journal     = "American Journal of Political Science",
  doi         = "10.1111/j.1540-5907.2011.00580.x",
  design      = paste(
    "One directed network of 30 actors (German toxic chemicals policy,",
    "1984/85 survey), for political and for technical information exchange",
    sprintf("(mean out-degree %.1f and %.1f).", degree_pol, degree_sci),
    "Models 1 and 3 have preference similarity",
    "only; Models 2 and 4 add the hypothesis terms."
  ),
  data        = "Public: btergm::chemnet; hdl:1902.1/17004.",
  note        = paste(
    "Estimates from Table 2 of the accepted manuscript. Size, mean",
    "out-degrees, actor types and the spread of preference similarity are",
    "computed from btergm::chemnet."
  ),
  assumptions = c(
    paste(
      "Preference similarity is max distance minus the Euclidean distance",
      sprintf("over six issues (SD %.2f). It is approximated by", ps_sd),
      sprintf("-absdiff() of a normal preference score with SD %.2f,", pref_sd),
      "which gives the same SD; the coefficient changes sign."
    ),
    paste(
      "Actor types drawn with the data's shares (governmental, scientific,",
      "interest groups, other), so each simulated network varies around the",
      "actual composition."
    ),
    paste(
      "Common committees, influence attribution and the other type of",
      "communication are dyadic covariates that do not come from node",
      "attributes, so they are left out of Models 2 and 4."
    )
  )
)

leifeld_prior <- function(mean_degree) {
  f <- function(x) stats::as.formula(x, env = globalenv())
  pow_net_prior(
    f(bquote(size ~ .(n))),
    f(bquote(mean_degree ~ .(mean_degree))),
    f(bquote(node("pref") ~ normal(0, .(pref_sd)))),
    f(bquote(node("type") ~ categorical(.(shares)))),
    directed    = TRUE,
    conditional = TRUE
  )
}

ps_effect <- function(network, model, estimate, se, result) {
  list(
    effect     = sprintf("Preference similarity, %s, Model %d", network, model),
    hypothesis = "Actors with similar preferences exchange more information",
    observed   = sprintf("%.2f (%.2f)", estimate, se), result = result,
    term = "absdiff.pref", n = 1, estimate = estimate, se = se
  )
}

leifeld2012_m1 <- do.call(pow_study, c(leifeld, list(
  label   = "political exchange, Model 1 (preference similarity only)",
  prior   = leifeld_prior(degree_pol),
  spec    = ~ -0.18 * absdiff('pref'),
  effects = effects(ps_effect("political", 1, 0.18, 0.06, "significant"))
)))

leifeld2012_m2 <- do.call(pow_study, c(leifeld, list(
  label   = "political exchange, Model 2 (full)",
  prior   = leifeld_prior(degree_pol),
  spec    = ~ -0.07 * absdiff('pref') + 0.82 * mutual +
    0.53 * nodeifactor('type', levels = I(1)) +
    0.05 * nodeofactor('type', levels = I(2)) +
    1.18 * nodematch('type', diff = TRUE, levels = I(3)) +
    1.26 * gwesp(0.1, fixed = TRUE) + -0.15 * gwdsp(0.1, fixed = TRUE),
  effects = effects(
    ps_effect("political", 2, 0.07, 0.07, "null"),
    list(
      effect = "Scientific ego, political, Model 2 (C2)",
      hypothesis = paste(
        "Scientific actors send technical, not political, information",
        "(a null the authors expect)"
      ),
      observed = "0.05 (0.09)", result = "null",
      term = "nodeofactor.type.2", n = 1, estimate = 0.05, se = 0.09
    ),
    list(
      effect = "Reciprocity, political, Model 2 (H2b)",
      hypothesis = "Actors return the information they receive",
      observed = "0.82 (0.06)", result = "significant",
      term = "mutual", n = 1, estimate = 0.82, se = 0.06
    ),
    list(
      effect = "Governmental alter, political, Model 2 (H4b)",
      hypothesis = "Governmental actors receive more information",
      observed = "0.53 (0.06)", result = "significant",
      term = "nodeifactor.type.1", n = 1, estimate = 0.53, se = 0.06
    ),
    list(
      effect = "Interest-group homophily, political, Model 2 (H5)",
      hypothesis = "Interest groups exchange information among themselves",
      observed = "1.18 (0.12)", result = "significant",
      term = "nodematch.type.3", n = 1, estimate = 1.18, se = 0.12
    )
  )
)))

leifeld2012_m3 <- do.call(pow_study, c(leifeld, list(
  label   = "technical exchange, Model 3 (preference similarity only)",
  prior   = leifeld_prior(degree_sci),
  spec    = ~ 0.02 * absdiff('pref'),
  effects = effects(ps_effect("technical", 3, -0.02, 0.11, "null"))
)))

leifeld2012_m4 <- do.call(pow_study, c(leifeld, list(
  label   = "technical exchange, Model 4 (full)",
  prior   = leifeld_prior(degree_sci),
  spec    = ~ 0.05 * absdiff('pref') + 1.86 * mutual +
    0.41 * nodeifactor('type', levels = I(1)) +
    1.51 * nodeofactor('type', levels = I(2)) +
    1.01 * nodematch('type', diff = TRUE, levels = I(3)) +
    0.43 * gwesp(0.1, fixed = TRUE) + -0.23 * gwdsp(0.1, fixed = TRUE),
  effects = effects(
    ps_effect("technical", 4, -0.05, 0.11, "null"),
    list(
      effect = "Reciprocity, technical, Model 4 (H2b)",
      hypothesis = "Actors return the information they receive",
      observed = "1.86 (0.15)", result = "significant",
      term = "mutual", n = 1, estimate = 1.86, se = 0.15
    ),
    list(
      effect = "Governmental alter, technical, Model 4 (H4b)",
      hypothesis = "Governmental actors receive more information",
      observed = "0.41 (0.07)", result = "significant",
      term = "nodeifactor.type.1", n = 1, estimate = 0.41, se = 0.07
    ),
    list(
      effect = "Scientific ego, technical, Model 4 (C2)",
      hypothesis = "Scientific actors send more technical information",
      observed = "1.51 (0.10)", result = "significant",
      term = "nodeofactor.type.2", n = 1, estimate = 1.51, se = 0.10
    ),
    list(
      effect = "Interest-group homophily, technical, Model 4 (H5)",
      hypothesis = "Interest groups exchange information among themselves",
      observed = "1.01 (0.32)", result = "significant",
      term = "nodematch.type.3", n = 1, estimate = 1.01, se = 0.32
    )
  )
)))

rm(committee, infrep, intpos, pol, scifrom, scito, types, sci, n, type,
   shares, d, degree_pol, degree_sci, pref_sd, ps_sd, leifeld, leifeld_prior,
   ps_effect)
