# Generated using AI (Claude). Not yet reviewed by a human.
#
# Goodreau, Kitts & Morris (2009) for `pow_studies`, sourced by
# data-raw/pow_studies.R. The paper fits one ERGM per Add Health school and
# reports neither school sizes nor compositions, so the case uses two schools
# whose profiles are public: the `ergm` package's faux.magnolia.high (a large
# school) and faux.mesa.high (a small one). Both were simulated from ERGMs fit
# to real Add Health schools, keeping each school's size, race composition and
# number of mutual friendships, so these numbers, and the grade and sex shares,
# are read off them here.
#
# The specification is the paper's full model: race and grade sociality and
# differential homophily, sex sociality and homophily, and GWESP. Both schools
# are conditioned on their edge count, unlike the paper: built from medians
# across schools, the model is near-degenerate without the edge constraint (the
# mean degree jumps between a near-empty and a dense network), so the edges
# coefficient cannot be calibrated to the schools' mean degrees.
#
# Defines `goodreau2009_large` and `goodreau2009_small`, one pow_study() per
# school.

utils::data(
  list    = c("faux.magnolia.high", "faux.mesa.high"),
  package = "ergm",
  envir   = environment()
)

# Size, mean degree, and race, grade and sex shares of an undirected
# `network`. White, Black and Hispanic come first, so the paper's three race
# effects are levels 1:3; grades are 7 to 12.
school_profile <- function(net) {
  n     <- network::network.size(net)
  race  <- network::get.vertex.attribute(net, "Race")
  grade <- network::get.vertex.attribute(net, "Grade")
  sex   <- network::get.vertex.attribute(net, "Sex")
  lev   <- c("White", "Black", "Hisp")
  lev   <- c(lev, sort(setdiff(unique(race), lev)))
  stopifnot(setequal(grade, 7:12))
  list(
    size         = n,
    mean_degree  = round(2 * network::network.edgecount(net) / n, 2),
    race         = lev,
    shares       = round(as.vector(table(factor(race, lev))) / n, 3),
    grade_shares = round(as.vector(table(factor(grade, 7:12))) / n, 3),
    male         = round(mean(sex == "M"), 3)
  )
}

# The school's prior: its size, mean degree (conditioned on), and race, grade
# and sex shares, drawn independently.
school_prior <- function(p) {
  f <- function(x) stats::as.formula(x, env = globalenv())
  pow_net_prior(
    f(bquote(size ~ .(p$size))),
    f(bquote(mean_degree ~ .(p$mean_degree))),
    f(bquote(node("race") ~ categorical(.(p$shares)))),
    f(bquote(node("grade") ~ categorical(.(p$grade_shares)))),
    f(bquote(node("sex") ~ bernoulli(.(p$male)))),
    conditional = TRUE
  )
}

# The paper's full model. Table 1 medians for White, Black and Hispanic
# homophily, for grade homophily (grades 7-12) and for sex homophily; race,
# grade and sex sociality at 0, about the level of the race terms in Figure 3;
# and GWESP at decay 0.25, with the coefficient read from Figure 4 for the
# school's size.
school_spec <- function(p, gwesp) {
  k <- length(p$race)
  stats::as.formula(
    bquote(
      ~ c(0.777, 2.486, 0.492) *
        nodematch("race", diff = TRUE, levels = I(1:3)) +
        .(rep(0, k - 1)) * nodefactor("race", levels = I(2:.(k))) +
        c(4.820, 4.032, 2.856, 1.860, 1.552, 2.249) *
        nodematch("grade", diff = TRUE) +
        c(0, 0, 0, 0, 0) * nodefactor("grade", levels = I(2:6)) +
        0.720 * nodematch("sex") +
        0 * nodefactor("sex", levels = I(1)) +
        .(gwesp) * gwesp(0.25, fixed = TRUE)
    ),
    env = globalenv()
  )
}

# The three race effects for a school; each is for a single school, as the
# paper fit each school on its own.
race_effects <- function(school, p) {
  pct <- function(r) round(100 * p$shares[p$race == r], 1)
  effects(
    list(
      effect     = sprintf("Hispanic homophily, %s school (%s%% Hispanic)",
                           school, pct("Hisp")),
      hypothesis = "Students prefer same-race friends",
      observed   = "Assortative in 25 of 40 schools (median 0.492)",
      result     = "null", term = "nodematch.race.3", n = 1,
      estimate   = 0.492
    ),
    list(
      effect     = sprintf("White homophily, %s school (%s%% White)",
                           school, pct("White")),
      hypothesis = "Students prefer same-race friends",
      observed   = "Assortative in 53 of 58 schools (median 0.777)",
      result     = "significant", term = "nodematch.race.1", n = 1,
      estimate   = 0.777
    ),
    list(
      effect     = sprintf("Black homophily, %s school (%s%% Black)",
                           school, pct("Black")),
      hypothesis = "Students prefer same-race friends",
      observed   = "Assortative in 35 of 37 schools (median 2.486)",
      result     = "significant", term = "nodematch.race.2", n = 1,
      estimate   = 2.486
    )
  )
}

# What the two studies share.
goodreau <- list(
  citation    = "Goodreau, Kitts & Morris (2009)",
  journal     = "Demography",
  doi         = "10.1353/dem.0.0045",
  data        = paste(
    "Add Health (restricted use). The ergm package's faux.magnolia.high and",
    "faux.mesa.high are public networks simulated from fits to two schools."
  ),
  note        = paste(
    "The paper gives the share of positive estimates per race (Table 1), not",
    "tests. Each effect is for a single school, as the paper fit each school",
    "on its own."
  ),
  assumptions = c(
    paste(
      "School size, race composition and mean degree are those of an ergm",
      "package network, one of the Add Health school profiles, not an",
      "average over the 59 schools."
    ),
    paste(
      "GWESP coefficient read from Figure 4: about 1.8 for the large school,",
      "the level it settles at above about 750 students, and about 1.0 for",
      "the small one."
    ),
    paste(
      "The paper's full model, with the Table 1 medians for race, grade and",
      "sex homophily. Race, grade and sex sociality at 0, about the level of",
      "the race terms in Figure 3. Race, grade and sex are drawn independently",
      "with the school's shares."
    ),
    paste(
      "Conditioned on the edge count, unlike the paper: without it, the model",
      "built from medians across schools is near-degenerate, and its edges",
      "coefficient cannot be calibrated to the school's mean degree."
    )
  )
)

design <- function(net, p) {
  paste(
    "One ERGM per Add Health school group (59 groups of grades 7-12, a high",
    "school and its feeder school when needed; 71-2,209 students), on mutual",
    "friendship ties within the group, fit without conditioning on the edge",
    "count (here conditioned on it). The paper reports neither sizes nor compositions; this study uses",
    sprintf(
      "the profile of the ergm package's %s: %d students, mean degree %.2f,",
      net, p$size, p$mean_degree
    ),
    sprintf("%.1f%% Hispanic.", 100 * p$shares[p$race == "Hisp"])
  )
}

large <- school_profile(faux.magnolia.high)
small <- school_profile(faux.mesa.high)

goodreau2009_large <- do.call(pow_study, c(goodreau, list(
  label   = "large school (faux.magnolia.high)",
  design  = design("faux.magnolia.high", large),
  prior   = school_prior(large),
  spec    = school_spec(large, 1.8),
  effects = race_effects("large", large)
)))

goodreau2009_small <- do.call(pow_study, c(goodreau, list(
  label   = "small school (faux.mesa.high)",
  design  = design("faux.mesa.high", small),
  prior   = school_prior(small),
  spec    = school_spec(small, 1.0),
  effects = race_effects("small", small)
)))

rm(faux.magnolia.high, faux.mesa.high, large, small, goodreau, design,
   school_profile, school_prior, school_spec, race_effects)
