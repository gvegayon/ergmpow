#' Published ERGM studies, as inputs to a power analysis
#'
#' Highly cited ERGM studies with null and significant results, and what is
#' needed to compute with `ergmpow` the power their designs had. The priors are
#' built from each paper's descriptives, or from its data when they are public,
#' and the effect sizes are its estimates. Values a paper does not report are
#' assumptions, listed in each study's `assumptions`.
#' `vignette("published-studies")` uses this dataset.
#'
#' Each entry has one prior and one specification, so it is one model of one
#' paper. A paper with several models, or with the same model fit to several
#' networks, is split into entries that share the citation and differ in
#' `label`: boys' and girls' networks for Lubbers, a large and a small school
#' for Goodreau et al., four models for Leifeld & Schneider, and six networks
#' for de la Haye et al. An entry `ergmpow` cannot compute has no model.
#'
#' The large school of Goodreau et al. (`goodreau2009_large`, 1,461 nodes) is
#' far bigger than the others (at most about 100 nodes). With the default MCMC
#' settings of [pow_information()] its chains do not settle, so its standard
#' errors come out too large and its power too low. Pass a larger burn-in to
#' [pow_study_power()], for instance
#' `pow_study_power(pow_studies$goodreau2009_large, burnin = 5e5)`, and check
#' that the results no longer change when it grows; see "MCMC settings and
#' large networks" in [pow_information()]. [pow_studies_power] was computed
#' that way.
#'
#' @format A [pow_study_list]: a named list of [pow_study()] objects, one per
#'   model. See [pow_study()] for the elements of each.
#'
#' @source The papers' DOIs; the build scripts are `data-raw/pow_studies.R`
#'   and `data-raw/studies/` in the package sources.
#' @seealso [pow_study_power()] to compute the power of each effect.
#' @examples
#' pow_studies
#' pow_studies$snijders2006
#' \donttest{
#' pow_study_power(pow_studies$snijders2006)
#' }
"pow_studies"

#' Precomputed power of the published ERGM studies
#'
#' The result of [pow_study_power()] for every entry of [pow_studies], so that
#' `vignette("published-studies")` can report it without running the
#' simulations. Power is at each study's own number of networks, with the
#' published estimate as the effect size, for a two-sided Wald test at the 5%
#' level; `n_required` is the number of networks for 80% power.
#'
#' The settings are those of [pow_information()], except the MCMC burn-in,
#' which grows with network size (300 steps per node of the largest network,
#' and at least the default): the default leaves the chains of large networks
#' unsettled and their standard errors too large.
#'
#' @format A data frame with one row per published effect: `id`, the entry of
#'   [pow_studies]; the columns of [pow_study_power()]; and `burnin`, the
#'   burn-in used. The attributes `ergmpow_version` and `date` record when it
#'   was computed.
#'
#' @source `data-raw/pow_studies_power.R` in the package sources.
#' @seealso [pow_studies], [pow_study_power()].
#' @examples
#' head(pow_studies_power[, c("id", "effect", "power", "n_required")])
"pow_studies_power"
