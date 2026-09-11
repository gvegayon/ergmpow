# Generated using AI (Claude). Not yet reviewed by a human.

# ---- signatures -------------------------------------------------------------

# Priors hold closures, whose serialisation drags in enclosing environments and
# is not stable across sessions. pow_sig() must reduce a prior to the values
# that actually determine the result.
p1 <- pow_net_prior(size ~ uniform(20, 100), density ~ uniform(0.05, 0.2))
p2 <- pow_net_prior(size ~ uniform(20, 100), density ~ uniform(0.05, 0.2))
p3 <- pow_net_prior(size ~ uniform(20, 101), density ~ uniform(0.05, 0.2))

expect_identical(ergmpow:::pow_sig(p1), ergmpow:::pow_sig(p2))
expect_false(identical(ergmpow:::pow_sig(p1), ergmpow:::pow_sig(p3)))

# Two identically-specified priors built in separate calls must hash the same,
# or the cache would never hit.
expect_identical(ergmpow:::pow_hash(ergmpow:::pow_sig(p1)),
                 ergmpow:::pow_hash(ergmpow:::pow_sig(p2)))

# Specifications: term order must not affect the signature.
s1 <- ergmpow:::pow_parse_spec(quote(-2 * edges + 0.5 * gwesp), directed = FALSE)
s2 <- ergmpow:::pow_parse_spec(quote(0.5 * gwesp + -2 * edges), directed = FALSE)
expect_identical(ergmpow:::pow_sig(s1), ergmpow:::pow_sig(s2))

# Unnamed lists keep their order, which is meaningful.
expect_equal(ergmpow:::pow_sig(list(1, 2, 3)), list(1, 2, 3))

# Functions and environments are dropped rather than hashed.
expect_null(ergmpow:::pow_sig(function(x) x))
expect_null(ergmpow:::pow_sig(new.env()))

# ---- cache ------------------------------------------------------------------

dir <- file.path(tempdir(), paste0("ergmpow-cache-", as.integer(runif(1, 1e6, 1e7))))
on.exit(unlink(dir, recursive = TRUE), add = TRUE)

key <- ergmpow:::pow_hash(list("a", 1))
expect_null(ergmpow:::pow_cache_get(key, dir))            # miss

expect_true(ergmpow:::pow_cache_put(key, list(value = 42), dir))
expect_equal(ergmpow:::pow_cache_get(key, dir)$value, 42) # hit

# Keys fan out over subdirectories so one run does not fill a single directory.
expect_true(file.exists(file.path(dir, substr(key, 1, 2), paste0(key, ".rds"))))

# A different key must not collide.
expect_null(ergmpow:::pow_cache_get(ergmpow:::pow_hash(list("b", 1)), dir))

# Caching can be switched off entirely.
expect_null(ergmpow:::pow_cache_get(key, NULL))
expect_false(ergmpow:::pow_cache_put(key, 1, NULL))

# ---- presets ----------------------------------------------------------------

sm <- pow_preset("smoke")
expect_equal(names(sm), c("n_configs", "E", "n_grid"))
expect_true(sm$n_configs < pow_preset("small")$n_configs)
expect_true(length(sm$n_grid) < length(pow_preset("full")$n_grid))
expect_true(all(diff(pow_preset("full")$n_grid) > 0))
expect_error(pow_preset("enormous"))

# ---- training design --------------------------------------------------------

d <- pow_training_design("smoke", seed = 99)
expect_equal(length(d), pow_preset("smoke")$n_configs)
expect_equal(attr(d, "E"), pow_preset("smoke")$E)
expect_equal(attr(d, "n_grid"), pow_preset("smoke")$n_grid)

# The design must be reproducible from its seed, or cached fits from one run
# would never be reused by the next.
d2 <- pow_training_design("smoke", seed = 99)
expect_identical(ergmpow:::pow_sig(d), ergmpow:::pow_sig(d2))
expect_false(identical(ergmpow:::pow_sig(d),
                       ergmpow:::pow_sig(pow_training_design("smoke", seed = 100))))

for (cf in d) {
  expect_inherits(cf$prior, "pow_net_prior")
  expect_inherits(cf$spec, "pow_spec")
  # edges is always present: it is the baseline every other term is relative to.
  expect_true("edges" %in% names(cf$spec$theta))
  # Directedness must be consistent between the prior and the specification,
  # and no term may appear that is invalid for it.
  expect_equal(cf$prior$directed, cf$spec$directed)
  expect_true(all(names(cf$spec$theta) %in% ergmpow:::pow_valid_keys(cf$directed)))
  # Size prior must be usable.
  expect_true(cf$prior$size$args$max > cf$prior$size$args$min)
  expect_true(cf$prior$density$args$min > 0 && cf$prior$density$args$max < 1)
}

# Masking must actually vary the models, otherwise the network would only ever
# see one specification and could not generalise.
term_sets <- unique(vapply(d, function(cf) paste(sort(names(cf$spec$theta)), collapse = ","),
                           character(1)))
expect_true(length(term_sets) > 1L)
