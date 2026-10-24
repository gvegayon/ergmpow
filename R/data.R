# Generated using AI (Claude). Not yet reviewed by a human.

#' Published ERGM studies, as inputs to a power analysis
#'
#' Highly cited ERGM studies with null and significant results, and what is
#' needed to compute with `ergmpow` the power their designs had. Only published
#' numbers are used: the priors are built from each paper's descriptives, and
#' the effect sizes are its estimates. Values a paper does not report are
#' assumptions, listed in `assumptions`. `vignette("published-studies")` uses
#' this dataset, and issue #28 tracks the cases.
#'
#' @format A named list with one element per study. Each study is a list with:
#' \describe{
#'   \item{`citation`, `journal`, `doi`}{The paper(s).}
#'   \item{`design`}{The networks the study used.}
#'   \item{`data`}{Where the data are, if they are available.}
#'   \item{`note`}{Why the study cannot be computed, or a caveat. `NULL` if
#'     none.}
#'   \item{`assumptions`}{Character vector of the values the paper does not
#'     report.}
#'   \item{`priors`}{Named list. Each element is a list of arguments to
#'     [pow_net_prior()] (formulas, and `directed` when the network is
#'     directed). `NULL` if the study cannot be computed.}
#'   \item{`models`}{Named list. Each element has `prior`, the name of an
#'     element of `priors`, and `spec`, a formula for [pow_spec()] with the
#'     published estimates as effect sizes. `NULL` if the study cannot be
#'     computed.}
#'   \item{`effects`}{A data frame with one row per published effect:
#'     `effect` (a label), `hypothesis`, `observed` (as published), `result`
#'     (`"null"` or `"significant"`), `model` and `term` (the element of
#'     `models` and the statistic it is tested on, `NA` if not computable),
#'     `n` (the number of networks), and the published `estimate` and `se`
#'     (`NA` if not reported). `estimate` is on the paper's scale, which can
#'     differ in sign from the term (see `assumptions`).}
#' }
#'
#' @source The papers' DOIs; the build script is `data-raw/pow_studies.R` in
#'   the package sources.
#' @examples
#' names(pow_studies)
#' s <- pow_studies$snijders2006
#' s$effects[, c("effect", "observed", "term", "n")]
#' \donttest{
#' info <- pow_information(
#'   do.call(pow_net_prior, s$priors[[s$models$m2$prior]]),
#'   pow_spec(s$models$m2$spec)
#' )
#' pow_curve(info, n = 1)
#' }
"pow_studies"
