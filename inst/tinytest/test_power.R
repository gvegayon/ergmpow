# Integration test of brute-force power estimation: pow_empirical() simulates
# and fits over a grid of sample sizes. See AGENTS.md -- caching and hashing are
# exercised through pow_empirical()'s public behaviour (repeat calls agree),
# not tested via the internal cache functions directly.

# ---- pow_empirical(): shape, caching, and reproducibility ---------------------

prior <- pow_net_prior(
  size           ~ uniform(20, 35),
  mean_degree    ~ 3,
  node('gender') ~ bernoulli(p = 0.5)
)
spec <- pow_spec(~ 1.0 * nodematch('gender'))
set.seed(2718)
cal <- pow_calibrate(prior, spec, n_setups = 10L, burnin = 5000L)

cdir <- file.path(tempdir(), paste0("ergmpow-it-", as.integer(runif(1, 1e6, 1e7))))
on.exit(unlink(cdir, recursive = TRUE), add = TRUE)

# Replicates per sample size: fewer on CRAN (see tests/tinytest.R).
n_rep <- if (at_home()) 6 else 2

r <- pow_empirical(
  prior,
  spec,
  n_grid      = c(4, 8),
  E           = n_rep,
  cache_dir   = cdir,
  calibration = cal,
  ncores      = 2L,
  seed        = 1L
)

expect_true(all(c("n", "term", "truth", "E_eff", "rejects", "power",
                  "coverage", "mean_se") %in% names(r)))
expect_equal(sort(unique(r$n)), c(4, 8))
expect_true(all(r$power >= 0 & r$power <= 1))
expect_true(all(r$rejects <= r$E_eff))
expect_true(is.numeric(attr(r, "fail_rate")))

# Standard errors must shrink as more networks are added: the single clearest
# sign that the multilevel model is pooling information correctly.
nm <- r[r$term == "nodematch.gender", ]
expect_true(nm$mean_se[nm$n == 8] < nm$mean_se[nm$n == 4])

# A cache hit must reproduce the first run exactly, not merely approximately.
r2 <- pow_empirical(
  prior,
  spec,
  n_grid      = c(4, 8),
  E           = n_rep,
  cache_dir   = cdir,
  calibration = cal,
  seed        = 1L
)
expect_equal(r$power, r2$power)
expect_equal(r$rejects, r2$rejects)
expect_equal(r$mean_se, r2$mean_se)

# Results must not depend on how many cores the work happened to be split over.
r3 <- pow_empirical(
  prior,
  spec,
  n_grid      = c(4, 8),
  E           = n_rep,
  cache_dir   = NULL,
  calibration = cal,
  ncores      = 1L,
  seed        = 1L
)
expect_equal(r$rejects, r3$rejects)

# Without a calibration, pow_empirical() runs one from `seed`, when given, so
# that repeated calls agree too, whatever the caller's random numbers.
# It runs a calibration per call, so at home only.
if (at_home()) {
  set.seed(1)
  d1 <- pow_empirical(prior, spec, n_grid = 4, E = 2, seed = 1L)
  set.seed(2)
  d2 <- pow_empirical(prior, spec, n_grid = 4, E = 2, seed = 1L)
  expect_equal(d1$mean_se, d2$mean_se)
}

# By default no seed is set: the tasks draw from the caller's random numbers,
# so set.seed() before the call reproduces it, and nothing is cached, since a
# result is not determined by its inputs.
ndir <- tempfile("ergmpow-noseed-")
dir.create(ndir)
set.seed(5)
n1 <- pow_empirical(
  prior,
  spec,
  n_grid      = 4,
  E           = 2,
  cache_dir   = ndir,
  calibration = cal
)
set.seed(5)
n2 <- pow_empirical(
  prior,
  spec,
  n_grid      = 4,
  E           = 2,
  cache_dir   = ndir,
  calibration = cal
)
expect_equal(n1$mean_se, n2$mean_se)
expect_equal(length(list.files(ndir, recursive = TRUE)), 0L)
unlink(ndir, recursive = TRUE)

# With a seed and no `cache_dir`, the cache goes to the session's temporary
# directory, never to the working directory.
wd_before <- list.files(getwd(), all.files = TRUE)
pow_empirical(prior, spec, n_grid = 4, E = 1, calibration = cal, seed = 3L)
expect_equal(list.files(getwd(), all.files = TRUE), wd_before)
expect_true(
  length(list.files(file.path(tempdir(), "ergmpow-cache"), recursive = TRUE)) >
    0L
)

# Arguments for the fit pass through to ergm(); skipping the log-likelihood
# leaves the estimates alone.
if (at_home()) {
  q0 <- pow_empirical(
    prior,
    spec,
    n_grid      = 4,
    E           = 2,
    cache_dir   = NULL,
    calibration = cal,
    seed        = 1L
  )
  q <- pow_empirical(
    prior,
    spec,
    n_grid      = 4,
    E           = 2,
    cache_dir   = NULL,
    calibration = cal,
    seed        = 1L,
    eval.loglik = FALSE
  )
  expect_equal(q$rejects, q0$rejects)
  expect_equal(q$mean_se, q0$mean_se)
}

# ---- a fit that runs out of time is killed, not waited for ---------------------
#
# Each fit runs in its own R session, so the limit holds even when ergm would
# swallow an interrupt. A timeout this short cannot be met (starting the
# session alone takes longer), so the fit must come back flagged as failed,
# quickly, and say why.

tn <- pow_sim_networks(prior, spec, n_networks = 3, calibration = cal)
t_out <- system.time(late <- pow_fit(tn, spec, timeout = 0.2))[["elapsed"]]
expect_false(attr(late, "converged"))
expect_equal(nrow(late), 0L)
expect_true(grepl("time limit", attr(late, "message")))
expect_true(t_out < 15)

# ...and the same fit with room to finish succeeds, in-session or not.
expect_true(attr(pow_fit(tn, spec, timeout = 120), "converged"))
expect_true(attr(pow_fit(tn, spec, timeout = Inf), "converged"))

# ---- degenerate samples are cached like any other outcome ---------------------
#
# A prior that can only produce empty networks fails every task as degenerate.
# Those failures must be cached, or a resumed run repeats all the work.

dprior <- pow_net_prior(size ~ uniform(30, 30), mean_degree ~ constant(0),
                        node('gender') ~ bernoulli(p = 0.5), conditional = TRUE)
dspec <- pow_spec(~ 0.5 * nodematch('gender'))
dd <- tempfile("ergmpow-degenerate-"); dir.create(dd)
for (i in 1:2) {
  expect_error(
    pow_empirical(
      dprior,
      dspec,
      n_grid    = 2,
      E         = 1,
      cache_dir = dd,
      seed      = 1L
    ),
    "degenerate"
  )
}
expect_true(length(list.files(dd, recursive = TRUE)) > 0L)
unlink(dd, recursive = TRUE)

# ---- running on a cluster -------------------------------------------------------

if (!at_home()) {
  exit_file("The cluster checks run at home only (see tests/tinytest.R).")
}
#
# A cluster you bring must give the same answer as `ncores`: each task seeds
# itself, so nothing depends on which worker ran it. The workers are made ready
# for you (library paths, ergmpow loaded), whether ergmpow is installed or loaded
# from source with devtools.

expect_error(
  pow_empirical(prior, spec, n_grid = 4, E = 2, cache_dir = NULL, cl = "not a cluster"),
  "cluster"
)
cl <- parallel::makeCluster(2L)
rc <- pow_empirical(
  prior,
  spec,
  n_grid      = c(4, 8),
  E           = n_rep,
  cache_dir   = NULL,
  cl          = cl,
  calibration = cal,
  seed        = 1L
)
expect_equal(rc$rejects, r3$rejects)
expect_equal(rc$mean_se, r3$mean_se)

# ...also under a non-default generator, which workers must be told about.
old_kind <- RNGkind("L'Ecuyer-CMRG")
rs <- pow_empirical(
  prior,
  spec,
  n_grid      = c(4, 8),
  E           = 3,
  cache_dir   = NULL,
  calibration = cal,
  seed        = 1L
)
rcl <- pow_empirical(
  prior,
  spec,
  n_grid      = c(4, 8),
  E           = 3,
  cache_dir   = NULL,
  cl          = cl,
  calibration = cal,
  seed        = 1L
)
RNGkind(old_kind[1L], old_kind[2L], old_kind[3L])
parallel::stopCluster(cl)
expect_equal(rcl$mean_se, rs$mean_se)
