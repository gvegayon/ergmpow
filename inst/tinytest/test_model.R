# The whole workflow: prior -> specification -> simulation -> training ->
# power curve -> required sample size.

if (pow_torch_available()) {
  design <- pow_training_design(list(n_configs = 4L, E = 4L, n_grid = c(4L, 10L, 20L)),
                                seed = 11)
  expect_error(pow_training_data(list(1)), "pow_training_design")

  td <- pow_training_data(design, cache_dir = NULL, verbose = FALSE)
  expect_inherits(td, "pow_training_data")
  expect_true(all(td$power$power >= 0 & td$power$power <= 1))
  expect_true(all(c("config", "key", "n", "power", "E_eff") %in% names(td$power)))

  model <- pow_train(td, hidden = 16L, epochs = 150L, seed = 3)
  expect_inherits(model, "pow_model")
  expect_equal(nrow(model$history), 150L)
  # The loss goes down: the network is learning something.
  expect_true(model$history$train[150L] < model$history$train[1L])

  # A model is plain data: it survives a round trip through disk, and predicts
  # without libtorch.
  f <- tempfile(fileext = ".rds"); saveRDS(model, f); m2 <- readRDS(f)

  prior <- pow_net_prior(size ~ uniform(20, 30), density ~ uniform(0.1, 0.15),
                         node('gender') ~ bernoulli(p = 0.5))
  spec <- pow_spec(~ 0.8 * nodematch('gender'), directed = FALSE)

  pr <- pow_predict(m2, prior, spec, n = c(5, 10, 15))
  expect_equal(pr, pow_predict(model, prior, spec, n = c(5, 10, 15)))
  expect_equal(names(pr), c("key", "n", "power"))
  expect_equal(pr$key, rep("nodematch", 3L))
  expect_true(all(pr$power > 0 & pr$power < 1))

  # Asking about sample sizes the model never saw is flagged, not hidden.
  expect_warning(pow_predict(model, prior, spec, n = 500), "extrapolation")

  # The prior and the specification must agree, as everywhere else.
  expect_error(pow_predict(model, prior, pow_spec(~ 0.5 * mutual, directed = TRUE), 10),
               "directed")

  # Required sample size: one row per term, and NA or a value inside the grid.
  rq <- pow_calc(model, prior, spec, power = 0.8)
  expect_equal(names(rq), c("key", "power", "n"))
  expect_equal(rq$key, "nodematch")
  expect_true(is.na(rq$n) || (rq$n >= 4 && rq$n <= 20))
  # Predicting is deterministic and leaves the caller's random numbers alone.
  set.seed(1); a <- runif(1)
  set.seed(1); invisible(pow_calc(model, prior, spec)); b <- runif(1)
  expect_equal(a, b)
}
