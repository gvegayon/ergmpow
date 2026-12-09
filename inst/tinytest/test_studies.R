# Generated using AI (Claude). Not yet reviewed by a human.
#
# Integration tests of published studies: the bundled `pow_studies`, a study
# built by a user with pow_study(), the list methods, and pow_study_power()
# end to end.

# The bundled studies ---------------------------------------------------------

expect_inherits(pow_studies, "pow_study_list")
expect_true(length(pow_studies) > 0L)
for (id in names(pow_studies)) {
  expect_inherits(pow_studies[[id]], "pow_study", info = id)
}

s <- summary(pow_studies)
expect_equal(s$id, names(pow_studies))
expect_true(all(s$computable))

eff <- as.data.frame(pow_studies)
expect_true(all(c("id", "citation", "label", "effect", "result", "term",
                  "n") %in% names(eff)))
expect_true(all(eff$result %in% c("null", "significant")))
expect_equal(nrow(eff), sum(s$null + s$significant))

expect_stdout(print(pow_studies), "published ERGM papers")
expect_stdout(print(pow_studies$snijders2006), "Same office")

# Subsetting and combining keep the class.
sub <- pow_studies[c("snijders2006", "leifeld2012_m2")]
expect_inherits(sub, "pow_study_list")
expect_equal(names(sub), c("snijders2006", "leifeld2012_m2"))

# A study built by a user -----------------------------------------------------

effects <- data.frame(
  effect     = c("Same office", "Same practice"),
  hypothesis = c("Partners in the same office collaborate",
                 "Partners in the same practice collaborate"),
  observed   = c("0.567 (0.103)", "0.382 (0.095)"),
  result     = c("significant", "significant"),
  term       = c("nodematch.office", "nodematch.practice"),
  n          = c(1, 1)
)
prior <- pow_net_prior(
  size             ~ 36,
  mean_degree      ~ 6.4,
  node('practice') ~ bernoulli(0.45),
  node('office')   ~ categorical(c(0.6, 0.3, 0.1)),
  conditional      = TRUE
)
mine <- pow_study(
  citation = "My study (2026)",
  doi      = "10.0000/none",
  design   = "One law firm.",
  prior    = prior,
  spec     = ~ 0.567 * nodematch('office') + 0.382 * nodematch('practice'),
  effects  = effects
)
expect_inherits(mine, "pow_study")
expect_inherits(mine$spec, "pow_spec")
# Missing optional columns are filled in.
expect_true(all(is.na(mine$effects$se)))

# A study ergmpow cannot compute: no prior, no spec, no terms.
moderator <- pow_study(
  citation = "Another study (2026)",
  doi      = "10.0000/none",
  design   = "Many classrooms.",
  effects  = data.frame(
    effect     = "Moderation by class size",
    hypothesis = "Homophily is stronger in larger classes",
    observed   = "Not significant",
    result     = "null"
  )
)
expect_stdout(print(moderator), "Not computable")
expect_false(summary(moderator)$computable)

both <- c(pow_studies, mine = mine)
expect_inherits(both, "pow_study_list")
expect_equal(length(both), length(pow_studies) + 1L)
expect_error(c(pow_studies, mine), "Name each single study")
expect_error(c(pow_studies, snijders2006 = mine), "must be unique")

# Errors a user can act on.
expect_error(
  pow_study("X", "doi", "d", effects = effects, prior = prior),
  "give both `prior` and `spec`"
)
expect_error(
  pow_study("X", "doi", "d", effects = effects),
  "have a `term` but the study has no `spec`"
)
bad <- effects
bad$result[1] <- "maybe"
expect_error(
  pow_study("X", "doi", "d", effects = bad, prior = prior,
            spec = ~ 0.5 * nodematch('office')),
  "\"null\" or \"significant\""
)
bad <- effects
bad$n[1] <- NA
expect_error(
  pow_study("X", "doi", "d", effects = bad, prior = prior,
            spec = ~ 0.5 * nodematch('office')),
  "no number of networks"
)
expect_error(
  pow_study("X", "doi", "d", effects = cbind(effects, model = "m"),
            prior = prior, spec = ~ 0.5 * nodematch('office')),
  "unknown column"
)

# Power end to end ------------------------------------------------------------

set.seed(1)
pw <- pow_study_power(
  c(mine = mine, moderator = moderator),
  n_setups = 4L,
  n_draws  = 10L,
  burnin   = 2000L
)
expect_equal(pw$id, c("mine", "mine", "moderator"))
expect_true(all(c("power", "se_ergmpow", "n_required") %in% names(pw)))
ok <- pw$id == "mine"
expect_true(all(pw$power[ok] > 0.05 & pw$power[ok] <= 1))
expect_true(all(pw$se_ergmpow[ok] > 0))
expect_true(all(pw$n_required[ok] >= 1))
expect_true(all(is.na(pw[!ok, c("power", "se_ergmpow", "n_required")])))

# A term that is not a statistic of the model.
wrong <- effects
wrong$term[2] <- "nodematch.gender"
expect_error(
  pow_study_power(
    pow_study("X", "doi", "d", effects = wrong, prior = prior,
              spec = ~ 0.567 * nodematch('office') +
                0.382 * nodematch('practice')),
    n_setups = 4L,
    n_draws  = 10L,
    burnin   = 2000L
  ),
  "not statistics of its model"
)

# The precomputed power must come from this version of the package: rerun
# data-raw/pow_studies_power.R after changing the power calculation.
expect_identical(
  attr(pow_studies_power, "ergmpow_version"),
  as.character(utils::packageVersion("ergmpow"))
)
expect_true(setequal(unique(pow_studies_power$id), names(pow_studies)))
expect_equal(
  nrow(pow_studies_power),
  sum(vapply(pow_studies, function(s) nrow(s$effects), integer(1)))
)
