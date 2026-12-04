# Generated using AI (Claude). Not yet reviewed by a human.
#
# Builds `pow_studies`: published ERGM studies, with what is needed to compute
# the power their designs had (see vignette("published-studies") and issue
# #28). Only published numbers are used. Run from the package root:
#
#   Rscript data-raw/pow_studies.R
#
# Each study is a list. `priors` holds the arguments to pow_net_prior(), and
# `models` the specifications, each naming the prior it uses. `effects` has
# one row per published effect; `model` and `term` are NA when the effect
# cannot be computed with ergmpow.

effects <- function(...) {
  rows <- list(...)
  out <- do.call(rbind, lapply(rows, function(r) {
    data.frame(
      effect     = r$effect,
      hypothesis = r$hypothesis,
      observed   = r$observed,
      result     = r$result,
      model      = if (is.null(r$model)) NA_character_ else r$model,
      term       = if (is.null(r$term)) NA_character_ else r$term,
      n          = if (is.null(r$n)) NA_real_ else r$n,
      estimate   = if (is.null(r$estimate)) NA_real_ else r$estimate,
      se         = if (is.null(r$se)) NA_real_ else r$se,
      stringsAsFactors = FALSE
    )
  }))
  rownames(out) <- NULL
  out
}

pow_studies <- list(

  lubbers2007 = list(
    citation    = "Lubbers (2003); Lubbers & Snijders (2007)",
    journal     = "Social Networks",
    doi         = c(
      "10.1016/s0378-8733(03)00013-3",
      "10.1016/j.socnet.2007.03.002"
    ),
    design      = paste(
      "Liking networks in 57 Dutch junior-high classes, at most three",
      "nominations. Each class is split into a boys' and a girls' network",
      "(10-20 students; averages 13 and 14), keeping those with at least 10",
      "students: 48 boys' and 54 girls' networks from the same 57 classes.",
      "Estimates are the ML Markov columns of Table 2 in Lubbers & Snijders",
      "(2007), which pool the 35 boys' and 34 girls' networks where the PL",
      "estimates of Lubbers (2003) converged; the ethnicity effect pools the",
      "23 and 24 of them with any ethnic-minority student."
    ),
    data        = "Not public; contact the authors.",
    note        = paste(
      "Effects, standard errors and numbers of networks come from Table 2",
      "(ML Markov) of Lubbers & Snijders (2007); network sizes, minority and",
      "same-primary-school shares from Table 2 of Lubbers (2003); mean",
      "out-degrees from Section 5.2.1 of Lubbers & Snijders (2007)."
    ),
    assumptions = c(
      paste(
        "Network size uniform over the published range of 10-20 (mean 15,",
        "against published averages of 13 boys and 14 girls)."
      ),
      paste(
        "Minority share of 10.8% (boys) and 11.5% (girls), the averages over",
        "all networks. The 23 and 24 networks behind the ethnicity effect",
        "have at least one minority student, so their share is likely higher",
        "and the power computed here is, if anything, too low."
      ),
      paste(
        "Primary school drawn from six equally likely schools, so that 1/6",
        "(16.7%) of dyads share a school, against the published 16.3% (boys)",
        "and 16.6% (girls)."
      ),
      "Two-star, transitivity and cyclicity terms left out.",
      "difethnic is the negative of nodematch('minority'), so the effect sign flips."
    ),
    priors      = list(
      boys  = list(
        size             ~ uniform(10, 20),
        mean_degree      ~ 2.63,
        node('minority') ~ bernoulli(0.108),
        node('primary')  ~ categorical(c(1, 1, 1, 1, 1, 1)),
        directed         = TRUE
      ),
      girls = list(
        size             ~ uniform(10, 20),
        mean_degree      ~ 2.77,
        node('minority') ~ bernoulli(0.115),
        node('primary')  ~ categorical(c(1, 1, 1, 1, 1, 1)),
        directed         = TRUE
      )
    ),
    models      = list(
      boys  = list(
        prior = "boys",
        spec  = ~ 2.015 * mutual + 0.070 * nodematch('minority') +
          0.750 * nodematch('primary')
      ),
      girls = list(
        prior = "girls",
        spec  = ~ 2.048 * mutual + 0.161 * nodematch('minority') +
          0.671 * nodematch('primary')
      )
    ),
    effects     = effects(
      list(
        effect = "Ethnic homophily, boys",
        hypothesis = "Students prefer classmates of the same ethnic status",
        observed = "difethnic -0.070 (0.105)", result = "null",
        model = "boys", term = "nodematch.minority", n = 23,
        estimate = -0.070, se = 0.105
      ),
      list(
        effect = "Ethnic homophily, girls",
        hypothesis = "Students prefer classmates of the same ethnic status",
        observed = "difethnic -0.161 (0.095)", result = "null",
        model = "girls", term = "nodematch.minority", n = 24,
        estimate = -0.161, se = 0.095
      ),
      list(
        effect = "Same primary school, boys",
        hypothesis = "Students from the same primary school are friends",
        observed = "0.750 (0.066)", result = "significant",
        model = "boys", term = "nodematch.primary", n = 35,
        estimate = 0.750, se = 0.066
      ),
      list(
        effect = "Same primary school, girls",
        hypothesis = "Students from the same primary school are friends",
        observed = "0.671 (0.053)", result = "significant",
        model = "girls", term = "nodematch.primary", n = 34,
        estimate = 0.671, se = 0.053
      )
    )
  ),

  goodreau2009 = list(
    citation    = "Goodreau, Kitts & Morris (2009)",
    journal     = "Demography",
    doi         = "10.1353/dem.0.0045",
    design      = paste(
      "One ERGM per Add Health school (59 schools, 71-2,209 students), on",
      "mutual, undirected friendship ties, with GWESP at decay 0.25."
    ),
    data        = "Add Health, restricted-use contract.",
    note        = "The paper gives the share of positive estimates, not tests.",
    assumptions = c(
      "A small school: 100-300 students.",
      "60% White, 15% Black, 5% Hispanic and 20% other.",
      "Mean degree of 3-4.",
      "GWESP of 1.8, the level the paper reports for larger schools."
    ),
    priors      = list(
      school = list(
        size         ~ uniform(100, 300),
        mean_degree  ~ uniform(3, 4),
        node('race') ~ categorical(c(0.6, 0.15, 0.05, 0.2))
      )
    ),
    models      = list(
      main = list(
        prior = "school",
        spec  = ~ c(0.777, 2.486, 0.492) *
          nodematch('race', diff = TRUE, levels = I(1:3)) +
          1.8 * gwesp(0.25, fixed = TRUE)
      )
    ),
    effects     = effects(
      list(
        effect = "Hispanic homophily, one school",
        hypothesis = "Students prefer same-race friends",
        observed = "Assortative in 25 of 40 schools (median 0.492)",
        result = "null", model = "main", term = "nodematch.race.3", n = 1,
        estimate = 0.492
      ),
      list(
        effect = "Hispanic homophily, pooled over 40 schools",
        hypothesis = "Students prefer same-race friends",
        observed = "Not fitted (per-school models only)",
        result = "null", model = "main", term = "nodematch.race.3", n = 40,
        estimate = 0.492
      ),
      list(
        effect = "White homophily, one school",
        hypothesis = "Students prefer same-race friends",
        observed = "Assortative in 53 of 58 schools (median 0.777)",
        result = "significant", model = "main", term = "nodematch.race.1",
        n = 1, estimate = 0.777
      ),
      list(
        effect = "Black homophily, one school",
        hypothesis = "Students prefer same-race friends",
        observed = "Assortative in 35 of 37 schools (median 2.486)",
        result = "significant", model = "main", term = "nodematch.race.2",
        n = 1, estimate = 2.486
      )
    )
  ),

  mcfarland2014 = list(
    citation    = "McFarland et al. (2014)",
    journal     = "American Sociological Review",
    doi         = "10.1177/0003122414554001",
    design      = paste(
      "Per-network ERGMs for 35 classrooms and 129 Add Health schools, then",
      "a multilevel meta-analysis."
    ),
    data        = "Classrooms: contact McFarland. Schools: Add Health, restricted.",
    note        = "Network-level moderators, which ergmpow cannot specify yet.",
    assumptions = character(),
    priors      = NULL,
    models      = NULL,
    effects     = effects(
      list(
        effect = "Electivity and selectivity on hierarchy",
        hypothesis = "Classroom features shape the hierarchy of friendships",
        observed = "No effect; the authors say they lack the power",
        result = "null", n = 35
      )
    )
  ),

  leifeld2012 = list(
    citation    = "Leifeld & Schneider (2012)",
    journal     = "American Journal of Political Science",
    doi         = "10.1111/j.1540-5907.2011.00580.x",
    design      = paste(
      "One directed network of 30 actors (German toxic chemicals policy,",
      "1983/84), for political and for technical information exchange."
    ),
    data        = "Public: btergm::chemnet; doi:10.7910/DVN/ONDFVJ.",
    note        = NULL,
    assumptions = c(
      paste(
        "Preference similarity (0 to about 4.9) approximated by -absdiff()",
        "on a preference score with SD 2 (mean distance about 2.3)."
      ),
      "Actor types: 30% governmental, 15% scientific, 40% interest groups, 15% other.",
      "Mean out-degree of 9-12 (political) and 2-3 (technical).",
      paste(
        "Common committees, influence attribution and the other type of",
        "communication (dyadic covariates) left out."
      )
    ),
    priors      = list(
      political = list(
        size         ~ 30,
        mean_degree  ~ uniform(9, 12),
        node('pref') ~ normal(0, 2),
        node('type') ~ categorical(c(0.3, 0.15, 0.4, 0.15)),
        directed     = TRUE
      ),
      technical = list(
        size         ~ 30,
        mean_degree  ~ uniform(2, 3),
        node('pref') ~ normal(0, 2),
        node('type') ~ categorical(c(0.3, 0.15, 0.4, 0.15)),
        directed     = TRUE
      )
    ),
    models      = list(
      m1 = list(prior = "political", spec = ~ -0.18 * absdiff('pref')),
      m2 = list(
        prior = "political",
        spec  = ~ -0.09 * absdiff('pref') +
          0.58 * nodeifactor('type', levels = I(1)) +
          0.02 * nodeofactor('type', levels = I(2)) +
          1.27 * nodematch('type', diff = TRUE, levels = I(3)) +
          1.36 * gwesp(0.1, fixed = TRUE) + -0.11 * gwdsp(0.1, fixed = TRUE)
      ),
      m4 = list(
        prior = "technical",
        spec  = ~ 0.04 * absdiff('pref') +
          0.21 * nodeifactor('type', levels = I(1)) +
          1.40 * nodeofactor('type', levels = I(2)) +
          1.22 * nodematch('type', diff = TRUE, levels = I(3)) +
          0.47 * gwesp(0.1, fixed = TRUE) + -0.13 * gwdsp(0.1, fixed = TRUE)
      )
    ),
    effects     = effects(
      list(
        effect = "Preference similarity, political (H1a)",
        hypothesis = "Similar preferences, more political exchange",
        observed = "0.09 (0.07) with controls", result = "null",
        model = "m2", term = "absdiff.pref", n = 1,
        estimate = 0.09, se = 0.07
      ),
      list(
        effect = "Preference similarity, technical (H1b)",
        hypothesis = "Similar preferences, less technical exchange",
        observed = "-0.04 (0.13) with controls", result = "null",
        model = "m4", term = "absdiff.pref", n = 1,
        estimate = -0.04, se = 0.13
      ),
      list(
        effect = "Preference similarity, political, no controls",
        hypothesis = "Similar preferences, more political exchange",
        observed = "0.18 (0.06)", result = "significant",
        model = "m1", term = "absdiff.pref", n = 1,
        estimate = 0.18, se = 0.06
      ),
      list(
        effect = "Governmental alter, political (H2a)",
        hypothesis = "Governmental actors receive more information",
        observed = "0.58 (0.06)", result = "significant",
        model = "m2", term = "nodeifactor.type.1", n = 1,
        estimate = 0.58, se = 0.06
      ),
      list(
        effect = "Scientific ego, technical (H2b)",
        hypothesis = "Scientific actors send more technical information",
        observed = "1.40 (0.11)", result = "significant",
        model = "m4", term = "nodeofactor.type.2", n = 1,
        estimate = 1.40, se = 0.11
      ),
      list(
        effect = "Interest-group homophily, political",
        hypothesis = "Interest groups exchange information among themselves",
        observed = "1.27 (0.16)", result = "significant",
        model = "m2", term = "nodematch.type.3", n = 1,
        estimate = 1.27, se = 0.16
      )
    )
  ),

  cranmer2011 = list(
    citation    = "Cranmer & Desmarais (2011)",
    journal     = "Political Analysis",
    doi         = "10.1093/pan/mpq037",
    design      = paste(
      "(a) 108th House cosponsorship network, 435 members, density 20-50%;",
      "(b) yearly conflict (MID) networks, 1870-1996, TERGM."
    ),
    data        = "Public: Fowler cosponsorship data; Maoz et al. (2006) replication data.",
    note        = paste(
      "(a) is too large and dense for a quick scaffold, and its small SEs",
      "point to collinearity with ideology rather than low power;",
      "(b) is a TERGM."
    ),
    assumptions = character(),
    priors      = NULL,
    models      = NULL,
    effects     = effects(
      list(
        effect = "Shared party",
        hypothesis = "Members of the same party cosponsor more",
        observed = "0.0688 (0.0257) without, 0.0029 (0.0062) with network terms",
        result = "null", n = 1, estimate = 0.0029, se = 0.0062
      ),
      list(
        effect = "Democratic peace",
        hypothesis = "Pairs of democracies fight less",
        observed = "-0.001 [-0.0035, 0.00010] in the TERGM",
        result = "null", estimate = -0.001
      ),
      list(
        effect = "Same state",
        hypothesis = "Members from the same state cosponsor more",
        observed = "2.0864 (0.0290)", result = "significant", n = 1,
        estimate = 2.0864, se = 0.0290
      ),
      list(
        effect = "Ideological distance",
        hypothesis = "Ideologically similar members cosponsor more",
        observed = "-1.0456 (0.0269)", result = "significant", n = 1,
        estimate = -1.0456, se = 0.0269
      )
    )
  ),

  smith2016 = list(
    citation    = "Smith et al. (2016); Kretschmer et al. (2023)",
    journal     = "American Journal of Sociology",
    doi         = c("10.1086/684032", "10.1086/727823"),
    design      = "Hundreds of CILS4EU classrooms, per-class ERGMs, then a meta-analysis.",
    data        = "CILS4EU through GESIS (ZA5353).",
    note        = "A class-level moderator, which ergmpow cannot specify yet.",
    assumptions = character(),
    priors      = NULL,
    models      = NULL,
    effects     = effects(
      list(
        effect = "Diversity and immigrant homophily",
        hypothesis = "Class diversity changes immigrant homophily (curvilinear)",
        observed = "No conclusive relationship after re-analysis",
        result = "null"
      )
    )
  ),

  snijders2006 = list(
    citation    = "Snijders, Pattison, Robins & Handcock (2006)",
    journal     = "Sociological Methodology",
    doi         = "10.1111/j.1467-9531.2006.00176.x",
    design      = paste(
      "Collaboration among the 36 partners of a law firm (Lazega),",
      "undirected, mean degree 6.4, conditional on the number of ties."
    ),
    data        = "Public (Lazega's lawyers).",
    note        = "Alternating k-triangles at lambda = 3 equal GWESP at decay log(3).",
    assumptions = c(
      "Seniority uniform over the ranks 1-36.",
      "45% corporate lawyers.",
      "10% women.",
      "Three offices with 60%, 30% and 10% of the partners."
    ),
    priors      = list(
      firm = list(
        size              ~ 36,
        mean_degree       ~ 6.4,
        node('seniority') ~ uniform(1, 36),
        node('practice')  ~ bernoulli(0.45),
        node('gender')    ~ bernoulli(0.1),
        node('office')    ~ categorical(c(0.6, 0.3, 0.1))
      )
    ),
    models      = list(
      m2 = list(
        prior = "firm",
        spec  = ~ 0.024 * nodecov('seniority') +
          0.373 * nodefactor('practice', levels = I(1)) +
          0.382 * nodematch('practice') + 0.354 * nodematch('gender') +
          0.567 * nodematch('office') + 0.610 * gwesp(log(3), fixed = TRUE)
      )
    ),
    effects     = effects(
      list(
        effect = "Same office", hypothesis = "Partners in the same office collaborate",
        observed = "0.567 (0.103)", result = "significant", model = "m2",
        term = "nodematch.office", n = 1, estimate = 0.567, se = 0.103
      ),
      list(
        effect = "Same practice", hypothesis = "Partners in the same practice collaborate",
        observed = "0.382 (0.095)", result = "significant", model = "m2",
        term = "nodematch.practice", n = 1, estimate = 0.382, se = 0.095
      ),
      list(
        effect = "Same gender", hypothesis = "Partners of the same gender collaborate",
        observed = "0.354 (0.116)", result = "significant", model = "m2",
        term = "nodematch.gender", n = 1, estimate = 0.354, se = 0.116
      ),
      list(
        effect = "Corporate practice", hypothesis = "Corporate lawyers collaborate more",
        observed = "0.373 (0.109)", result = "significant", model = "m2",
        term = "nodefactor.practice.1", n = 1, estimate = 0.373, se = 0.109
      ),
      list(
        effect = "Seniority", hypothesis = "Senior partners collaborate more",
        observed = "0.024 (0.006)", result = "significant", model = "m2",
        term = "nodecov.seniority", n = 1, estimate = 0.024, se = 0.006
      )
    )
  ),

  delahaye2010 = list(
    citation    = "de la Haye, Robins, Mohr & Wilson (2010)",
    journal     = "Social Networks",
    doi         = "10.1016/j.socnet.2009.09.001",
    design      = "Three school friendship networks, one ERGM each.",
    data        = "Not public.",
    note        = "Checked only from the abstract; the estimates are still needed.",
    assumptions = character(),
    priors      = NULL,
    models      = NULL,
    effects     = effects(
      list(
        effect = "Physical-activity homophily",
        hypothesis = "Friends are similar in physical activity",
        observed = "In 2 of 3 networks", result = "null", n = 3
      )
    )
  ),

  wimmer2010 = list(
    citation    = "Wimmer & Lewis (2010)",
    journal     = "American Journal of Sociology",
    doi         = "10.1086/653658",
    design      = "One Facebook network of about 740 students.",
    data        = "Withdrawn in 2010 over privacy concerns.",
    note        = "The null terms are not verified.",
    assumptions = character(),
    priors      = NULL,
    models      = NULL,
    effects     = effects(
      list(
        effect = "Racial homophily", hypothesis = "Students prefer same-race friends",
        observed = "Weaker than expected (not verified)", result = "null", n = 1
      )
    )
  ),

  krivitsky2023 = list(
    citation    = "Krivitsky, Coletti & Hens (2023)",
    journal     = "Journal of the American Statistical Association",
    doi         = "10.48550/arXiv.2202.03685",
    design      = "317 household contact networks, with an edges x log(n) adjustment.",
    data        = "Public: ergm.multi::Goeyvaerts.",
    note        = "Network-level effects, which ergmpow cannot specify yet.",
    assumptions = character(),
    priors      = NULL,
    models      = NULL,
    effects     = effects(
      list(
        effect = "Population density", hypothesis = "Density changes household contact",
        observed = "0.04 (0.031)", result = "null", n = 317,
        estimate = 0.04, se = 0.031
      ),
      list(
        effect = "Brussels", hypothesis = "Brussels households differ",
        observed = "0.1 (0.19)", result = "null", n = 317,
        estimate = 0.1, se = 0.19
      )
    )
  )
)

save(pow_studies, file = "data/pow_studies.rda", compress = "bzip2")
