# Generated using AI (Claude). Not yet reviewed by a human.
#
# Integration test of the power-estimation workflow: pow_training_design() /
# pow_preset() to sample the training space, and pow_empirical() to estimate
# power over a grid of sample sizes. See AGENTS.md -- caching and hashing are
# exercised through pow_empirical()'s public behaviour (repeat calls agree),
# not tested via the internal cache functions directly.

# ---- presets ------------------------------------------------------------------

sm <- pow_preset("smoke")
expect_equal(names(sm), c("n_configs", "E", "n_grid"))
expect_true(sm$n_configs < pow_preset("small")$n_configs)
expect_true(length(sm$n_grid) < length(pow_preset("full")$n_grid))
expect_true(all(diff(pow_preset("full")$n_grid) > 0))
expect_error(pow_preset("enormous"))

# ---- training design ------------------------------------------------------------

d <- pow_training_design("smoke", seed = 99)
expect_equal(length(d), pow_preset("smoke")$n_configs)
expect_equal(attr(d, "E"), pow_preset("smoke")$E)
expect_equal(attr(d, "n_grid"), pow_preset("smoke")$n_grid)

for (cf in d) {
  expect_inherits(cf$prior, "pow_net_prior")
  expect_inherits(cf$spec, "pow_spec")
  # Density is set by the prior, so a specification never carries edges terms,
  # and every one has something to estimate.
  expect_false(any(c("edges", "edges_logn") %in% names(cf$spec$theta)))
  expect_true(length(cf$spec$theta) >= 1L)
  expect_equal(cf$prior$directed, cf$spec$directed)
}

# Specifications stay estimable: at most one geometrically weighted term, and
# never one together with a star term. Both are hard to fit, and mixed they are
# near-collinear. Checked over a large design, since the rule is about every
# configuration, not the few in the smoke preset.
big <- pow_training_design(list(n_configs = 400L, E = 1L, n_grid = 5L), seed = 7)
gw    <- vapply(big, function(cf) sum(c("gwesp", "gwdsp") %in% names(cf$spec$theta)), 1L)
stars <- vapply(big, function(cf) sum(c("kstar2", "kstar3") %in% names(cf$spec$theta)), 1L)
expect_true(all(gw <= 1L))
expect_true(all(gw == 0L | stars == 0L))
expect_true(any(gw == 1L) && any(stars > 0L))   # both families do get sampled

# Masking must actually vary the models sampled, or the network would only ever
# see one specification and could not generalise.
term_sets <- unique(vapply(d, function(cf) paste(sort(names(cf$spec$theta)), collapse = ","),
                           character(1)))
expect_true(length(term_sets) > 1L)

# ---- pow_empirical(): shape, caching, and reproducibility ---------------------

prior <- pow_net_prior(
  size           ~ uniform(20, 35),
  density        ~ uniform(0.10, 0.14),
  node('gender') ~ bernoulli(p = 0.5)
)
spec <- pow_spec(~ 1.0 * nodematch('gender'), directed = FALSE)

cdir <- file.path(tempdir(), paste0("ergmpow-it-", as.integer(runif(1, 1e6, 1e7))))
on.exit(unlink(cdir, recursive = TRUE), add = TRUE)

options(ergmpow.cores = 2L)
r <- pow_empirical(prior, spec, n_grid = c(4, 8), E = 6, cache_dir = cdir)

expect_true(all(c("n", "key", "truth", "E_eff", "rejects", "power",
                  "coverage", "mean_se") %in% names(r)))
expect_equal(sort(unique(r$n)), c(4, 8))
expect_true(all(r$power >= 0 & r$power <= 1))
expect_true(all(r$rejects <= r$E_eff))
expect_true(is.numeric(attr(r, "fail_rate")))

# Standard errors must shrink as more networks are added: the single clearest
# sign that the multilevel model is pooling information correctly.
nm <- r[r$key == "nodematch", ]
expect_true(nm$mean_se[nm$n == 8] < nm$mean_se[nm$n == 4])

# A cache hit must reproduce the first run exactly, not merely approximately.
r2 <- pow_empirical(prior, spec, n_grid = c(4, 8), E = 6, cache_dir = cdir)
expect_equal(r$power, r2$power)
expect_equal(r$rejects, r2$rejects)
expect_equal(r$mean_se, r2$mean_se)

# Results must not depend on how many cores the work happened to be split over.
options(ergmpow.cores = 1L)
r3 <- pow_empirical(prior, spec, n_grid = c(4, 8), E = 6, cache_dir = NULL)
options(ergmpow.cores = 2L)
expect_equal(r$rejects, r3$rejects)

# ---- null calibration ----------------------------------------------------------
#
# The single most important correctness check in this package: a term with a
# true effect of zero must be rejected at (approximately) the nominal alpha,
# neither much more nor much less.

null_spec <- pow_spec(~ 0 * nodematch('gender'), directed = FALSE)
rn <- pow_empirical(prior, null_spec, n_grid = 15, E = 120, cache_dir = NULL)
nm_n <- rn[rn$key == "nodematch", ]
ci <- binom.test(nm_n$rejects, nm_n$E_eff, 0.05)$conf.int
expect_true(ci[1] <= 0.05 && ci[2] >= 0.05)

# ---- power rises with sample size -----------------------------------------------

weak <- pow_spec(~ 0.45 * nodematch('gender'), directed = FALSE)
rw <- pow_empirical(prior, weak, n_grid = c(3, 25), E = 40, cache_dir = NULL)
pw <- rw[rw$key == "nodematch", ]
expect_true(pw$power[pw$n == 25] > pw$power[pw$n == 3])

# ---- a fit that runs out of time is killed, not waited for ---------------------
#
# Each fit runs in its own R session, so the limit holds even when ergm would
# swallow an interrupt. A timeout this short cannot be met (starting the
# session alone takes longer), so the fit must come back flagged as failed,
# quickly, and say why.

tn <- pow_sim_networks(prior, spec, n_networks = 3)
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

dprior <- pow_net_prior(size ~ uniform(30, 30), density ~ uniform(0.0001, 0.0001),
                        node('gender') ~ bernoulli(p = 0.5))
dspec <- pow_spec(~ 0.5 * nodematch('gender'), directed = FALSE)
dd <- tempfile("ergmpow-degenerate-"); dir.create(dd)
for (i in 1:2) {
  expect_error(
    pow_empirical(dprior, dspec, n_grid = 2, E = 1, cache_dir = dd),
    "degenerate"
  )
}
expect_true(length(list.files(dd, recursive = TRUE)) > 0L)
unlink(dd, recursive = TRUE)

# ---- running on a cluster -------------------------------------------------------
#
# A cluster replaces forked processes, and must give the same answer: each task
# seeds itself, so nothing depends on which worker ran it. Workers need the
# package installed, so this runs only when ergmpow is (as under R CMD check),
# not when it is loaded from source with devtools.

expect_error(
  pow_empirical(prior, spec, n_grid = 4, E = 2, cache_dir = NULL, cl = "not a cluster"),
  "cluster"
)
if (!is.null(utils::packageDescription("ergmpow")$Built) &&
    requireNamespace("parallel", quietly = TRUE)) {
  cl <- parallel::makeCluster(2L)
  set_libs <- function(p) .libPaths(p)
  environment(set_libs) <- globalenv()   # `.libPaths` itself is a closure: shipping it would change a copy
  parallel::clusterCall(cl, set_libs, .libPaths())
  rc <- pow_empirical(prior, spec, n_grid = c(4, 8), E = 6, cache_dir = NULL, cl = cl)
  expect_equal(rc$rejects, r3$rejects)
  expect_equal(rc$mean_se, r3$mean_se)

  # ...also under a non-default generator, which workers must be told about.
  old_kind <- RNGkind("L'Ecuyer-CMRG")
  rs <- pow_empirical(prior, spec, n_grid = c(4, 8), E = 3, cache_dir = NULL)
  rcl <- pow_empirical(prior, spec, n_grid = c(4, 8), E = 3, cache_dir = NULL, cl = cl)
  RNGkind(old_kind[1L], old_kind[2L], old_kind[3L])
  parallel::stopCluster(cl)
  expect_equal(rcl$mean_se, rs$mean_se)
}
