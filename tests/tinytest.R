# The longer checks (fits of many simulated samples, clusters of workers) run
# "at home" only: under `make test`, devtools::check() and CI, which set
# NOT_CRAN=true, but not on CRAN.
if (requireNamespace("tinytest", quietly = TRUE)) {
  tinytest::test_package(
    "ergmpow",
    at_home = identical(Sys.getenv("NOT_CRAN"), "true")
  )
}
