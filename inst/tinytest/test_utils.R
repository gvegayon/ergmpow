# Generated using AI (Claude). Not yet reviewed by a human.

# ---- pow_hash ---------------------------------------------------------------

x <- list(theta = c(edges = -3, mutual = 1.5), n = 10L, sizes = c(20L, 30L))

expect_equal(nchar(ergmpow:::pow_hash(x)), 32L)
expect_true(grepl("^[0-9a-f]{32}$", ergmpow:::pow_hash(x)))

# Same object, same digest.
expect_identical(ergmpow:::pow_hash(x), ergmpow:::pow_hash(x))

# A perturbation anywhere in the object changes the digest.
y <- x; y$n <- 11L
expect_false(identical(ergmpow:::pow_hash(x), ergmpow:::pow_hash(y)))

z <- x; z$theta[["mutual"]] <- 1.5000001
expect_false(identical(ergmpow:::pow_hash(x), ergmpow:::pow_hash(z)))

# ---- pow_cores --------------------------------------------------------------

# An explicit option always wins.
op <- options(ergmpow.cores = 2L)
expect_equal(ergmpow:::pow_cores(), 2L)
options(op)

# A nonsensical setting is floored at one core rather than erroring.
op <- options(ergmpow.cores = 0L)
expect_equal(ergmpow:::pow_cores(), 1L)
options(op)

# Never more cores than the machine actually has.
op <- options(ergmpow.cores = 10000L)
expect_true(ergmpow:::pow_cores() <= parallel::detectCores())
options(op)

# With no option set, the default must respect the R CMD check / CRAN limit of
# two simultaneous workers. Ignoring this makes every parallel example fail the
# check, which is how this guard came to exist.
op <- options(ergmpow.cores = NULL)
old_env <- Sys.getenv("_R_CHECK_LIMIT_CORES_", unset = NA)

Sys.setenv("_R_CHECK_LIMIT_CORES_" = "TRUE")
expect_equal(ergmpow:::pow_cores(), 2L)

Sys.unsetenv("_R_CHECK_LIMIT_CORES_")
expect_equal(ergmpow:::pow_cores(), min(5L, parallel::detectCores()))

if (is.na(old_env)) Sys.unsetenv("_R_CHECK_LIMIT_CORES_") else
  Sys.setenv("_R_CHECK_LIMIT_CORES_" = old_env)
options(op)

# ---- pow_lapply -------------------------------------------------------------

# Sequential path must agree with lapply().
expect_equal(
  ergmpow:::pow_lapply(1:4, function(i) i^2, mc.cores = 1L),
  lapply(1:4, function(i) i^2)
)

# Parallel path must give the same answer, in the same order.
expect_equal(
  ergmpow:::pow_lapply(1:8, function(i) i * 2, mc.cores = 2L),
  lapply(1:8, function(i) i * 2)
)

# ---- torch guard ------------------------------------------------------------

expect_true(is.logical(pow_torch_available()))
expect_equal(length(pow_torch_available()), 1L)

if (!pow_torch_available()) {
  expect_error(ergmpow:::pow_require_torch("Training"), "libtorch")
} else {
  expect_true(ergmpow:::pow_require_torch("Training"))
}

# ---- %||% -------------------------------------------------------------------

expect_equal(ergmpow:::`%||%`(NULL, 5), 5)
expect_equal(ergmpow:::`%||%`(1, 5), 1)
expect_equal(ergmpow:::`%||%`(NA, 5), NA)
