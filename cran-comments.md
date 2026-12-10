## New submission

This is the first CRAN submission of ergmpow.

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.

## Test environments

* Local: macOS 15 (aarch64), R 4.5
* GitHub Actions: ubuntu-latest, macOS-latest and windows-latest (R release)

## Notes for the reviewers

* The vignettes are written in Quarto and built with the quarto package
  (`VignetteBuilder: quarto`), so they need the Quarto command line tool,
  declared in `SystemRequirements`.
* The examples that fit models or simulate many networks are wrapped in
  `\donttest{}`; the slowest takes about 20 seconds. Those that use parallel
  workers start at most two.
* The longer tests run only when `NOT_CRAN` is `"true"`. On CRAN the suite
  takes about a minute and a half.
* `pow_empirical()` writes its fit cache, when asked to, to a folder in
  `tempdir()` by default; users can choose another folder through its
  `cache_dir` argument or the `ergmpow.cache_dir` option. It sets a seed only
  when the user passes one.
