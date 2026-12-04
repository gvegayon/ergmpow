# Generated using AI (Claude). Not yet reviewed by a human.
#
# Goodreau, Kitts & Morris (2009) for `pow_studies`, sourced by
# data-raw/pow_studies.R. The paper fits one ERGM per Add Health school and
# reports neither school sizes nor compositions, so the case uses two schools
# whose profiles are public: the `ergm` package's faux.magnolia.high (a large
# school) and faux.mesa.high (a small one). Both were simulated from ERGMs fit
# to real Add Health schools, keeping each school's size, race composition and
# number of mutual friendships, so these three numbers are read off them here.
#
# Defines `goodreau2009`, the study's element of `pow_studies`.

utils::data(
  list    = c("faux.magnolia.high", "faux.mesa.high"),
  package = "ergm",
  envir   = environment()
)

# Size, mean degree and race shares of an undirected `network`, with White,
# Black and Hispanic first, so the paper's three race effects are levels 1:3.
school_profile <- function(net) {
  n    <- network::network.size(net)
  race <- network::get.vertex.attribute(net, "Race")
  lev  <- c("White", "Black", "Hisp")
  lev  <- c(lev, sort(setdiff(unique(race), lev)))
  list(
    size        = n,
    mean_degree = round(2 * network::network.edgecount(net) / n, 2),
    race        = lev,
    shares      = round(as.vector(table(factor(race, lev))) / n, 3)
  )
}

# Arguments to pow_net_prior(): the school's size and race shares, and its mean
# degree as the target of the calibrated (unconditional) mode.
school_prior <- function(p) {
  f <- function(x) stats::as.formula(x, env = globalenv())
  list(
    f(bquote(size ~ .(p$size))),
    f(bquote(mean_degree ~ .(p$mean_degree))),
    f(bquote(edges_logn ~ -1)),
    f(bquote(node("race") ~ categorical(.(p$shares))))
  )
}

# Table 1 medians for White, Black and Hispanic homophily; each other race's
# sociality at 0, the level of the race sociality terms in Figure 3; and GWESP
# at decay 0.25, with the coefficient read from Figure 4 for the school's size.
school_spec <- function(p, gwesp) {
  k <- length(p$race)
  stats::as.formula(
    bquote(
      ~ c(0.777, 2.486, 0.492) *
        nodematch("race", diff = TRUE, levels = I(1:3)) +
        .(rep(0, k - 1)) * nodefactor("race", levels = I(2:.(k))) +
        .(gwesp) * gwesp(0.25, fixed = TRUE)
    ),
    env = globalenv()
  )
}

large <- school_profile(faux.magnolia.high)
small <- school_profile(faux.mesa.high)

# One row per race effect and school; every effect is for a single school, as
# the paper fit each school on its own.
race_effects <- function(school, model, p) {
  pct <- function(r) round(100 * p$shares[p$race == r], 1)
  list(
    list(
      effect     = sprintf("Hispanic homophily, %s school (%s%% Hispanic)",
                           school, pct("Hisp")),
      hypothesis = "Students prefer same-race friends",
      observed   = "Assortative in 25 of 40 schools (median 0.492)",
      result     = "null", model = model, term = "nodematch.race.3", n = 1,
      estimate   = 0.492
    ),
    list(
      effect     = sprintf("White homophily, %s school (%s%% White)",
                           school, pct("White")),
      hypothesis = "Students prefer same-race friends",
      observed   = "Assortative in 53 of 58 schools (median 0.777)",
      result     = "significant", model = model, term = "nodematch.race.1",
      n = 1, estimate = 0.777
    ),
    list(
      effect     = sprintf("Black homophily, %s school (%s%% Black)",
                           school, pct("Black")),
      hypothesis = "Students prefer same-race friends",
      observed   = "Assortative in 35 of 37 schools (median 2.486)",
      result     = "significant", model = model, term = "nodematch.race.2",
      n = 1, estimate = 2.486
    )
  )
}

goodreau2009 <- list(
  citation    = "Goodreau, Kitts & Morris (2009)",
  journal     = "Demography",
  doi         = "10.1353/dem.0.0045",
  design      = paste(
    "One ERGM per Add Health school group (59 groups of grades 7-12, a high",
    "school and its feeder school when needed; 71-2,209 students), on mutual",
    "friendship ties within the group, fit without conditioning on the edge",
    "count. The paper reports neither sizes nor compositions, so the case uses",
    "two school profiles from the ergm package:",
    sprintf(
      "faux.magnolia.high (%d students, mean degree %.2f, %.1f%% Hispanic)",
      large$size, large$mean_degree,
      100 * large$shares[large$race == "Hisp"]
    ),
    sprintf(
      "and faux.mesa.high (%d students, mean degree %.2f, %.1f%% Hispanic).",
      small$size, small$mean_degree,
      100 * small$shares[small$race == "Hisp"]
    )
  ),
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
      "School size, race composition and mean degree are those of the ergm",
      "package's faux.magnolia.high and faux.mesa.high, two of the Add Health",
      "school profiles, not an average over the 59 schools."
    ),
    paste(
      "GWESP coefficient read from Figure 4: about 1.8 for the large school,",
      "the level it settles at above about 750 students, and about 1.0 for",
      "the small one."
    ),
    paste(
      "Race sociality at 0, about the level in Figure 3. Grade and sex terms",
      "are left out; they barely change the power of the race effects."
    ),
    paste(
      "Not conditioned on the edge count: the edges coefficient is calibrated",
      "to the school's mean degree, with edges_logn = -1."
    )
  ),
  priors      = list(
    large = school_prior(large),
    small = school_prior(small)
  ),
  models      = list(
    large = list(prior = "large", spec = school_spec(large, 1.8)),
    small = list(prior = "small", spec = school_spec(small, 1.0))
  ),
  effects     = do.call(effects, c(
    race_effects("large", "large", large),
    race_effects("small", "small", small)
  ))
)

rm(faux.magnolia.high, faux.mesa.high, large, small, school_profile,
   school_prior, school_spec, race_effects)
