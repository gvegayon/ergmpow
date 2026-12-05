# Generated using AI (Claude). Not yet reviewed by a human.

#' Published ERGM studies, as inputs to a power analysis
#'
#' Highly cited ERGM studies with null and significant results, and what is
#' needed to compute with `ergmpow` the power their designs had. Only published
#' numbers are used: the priors are built from each paper's descriptives, and
#' the effect sizes are its estimates. Values a paper does not report are
#' assumptions, listed in each study's `assumptions`.
#' `vignette("published-studies")` uses this dataset, and issue #28 tracks the
#' cases.
#'
#' Each entry has one prior and one specification, so it is one model of one
#' paper. A paper with several models, or with the same model fit to several
#' networks, is split into entries that share the citation and differ in
#' `label`: boys' and girls' networks for Lubbers, a large and a small school
#' for Goodreau et al., four models for Leifeld & Schneider, and six networks
#' for de la Haye et al. An entry `ergmpow` cannot compute has no model.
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
