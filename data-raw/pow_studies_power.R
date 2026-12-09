# Generated using AI (Claude). Not yet reviewed by a human.
#
# Builds `pow_studies_power`: the power of every effect in `pow_studies`,
# computed once so that vignette("published-studies") only reads it. Run from
# the package root, after data-raw/pow_studies.R:
#
#   Rscript data-raw/pow_studies_power.R
#
# Rerun it whenever pow_information() or its defaults change. A test checks
# that the stored ergmpow version matches the package's.
#
# The MCMC burn-in grows with network size: the default (20,000 steps) leaves
# the chains of large networks unsettled and their SEs too large (issue #37).
# Each network gets 300 steps per node of its largest size, and at least the
# default. The other settings are pow_information()'s defaults.

pkgload::load_all(quiet = TRUE)

# The largest network size a study's prior can draw.
max_size <- function(prior) {
  a <- prior$size$args
  if (!is.null(a$max)) a$max else if (!is.null(a$value)) a$value else
    stop("Unknown size distribution: ", prior$size$name)
}

burnin_for <- function(study) {
  max(20000, 300 * max_size(study$prior))
}

pow_studies_power <- do.call(rbind, lapply(names(pow_studies), function(id) {
  study  <- pow_studies[[id]]
  burnin <- burnin_for(study)
  message(id, ": burn-in ", format(burnin, big.mark = ","))
  set.seed(2810)
  elapsed <- system.time(
    res <- pow_study_power(study, burnin = burnin)
  )[["elapsed"]]
  message("  ", round(elapsed), " s")
  cbind(id = id, res, burnin = burnin, stringsAsFactors = FALSE)
}))
rownames(pow_studies_power) <- NULL

attr(pow_studies_power, "ergmpow_version") <- as.character(
  utils::packageVersion("ergmpow")
)
attr(pow_studies_power, "date") <- format(Sys.Date())

save(
  pow_studies_power,
  file     = "data/pow_studies_power.rda",
  compress = "bzip2"
)
