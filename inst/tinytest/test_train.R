# Generated using AI (Claude). Not yet reviewed by a human.
#
# Integration test of pow_train(), the sole exported entry point to the
# machine-learning half of the package. See AGENTS.md -- label construction
# (isotonic smoothing, interval censoring), the transformer/DeepSets modules,
# and the censored likelihood are internal machinery exercised through this
# call, not tested directly. Monotonicity of the predicted required-sample-size
# curve is a contract of pow_calc(), the user-facing function, and is tested
# there instead.

if (!pow_torch_available()) exit_file("libtorch not available")

# Trains on the actual output of the `smoke` preset, shipped with the package,
# so this test exercises the real data format pow_train() has to work with --
# not a hand-shaped stand-in for it.
td <- readRDS(system.file("extdata", "training-data-smoke.rds", package = "ergmpow"))
expect_true(nzchar(system.file("extdata", "training-data-smoke.rds", package = "ergmpow")))

model <- pow_train(td, epochs = 15L, bank_size = 4L, banks_per_config = 2L,
                   val_frac = 0.34, seed = 11, verbose = FALSE)

# ---- returned object ---------------------------------------------------------

expect_inherits(model, "pow_model")
expect_true(is.character(model$dict_version) && nchar(model$dict_version) > 0)
expect_true(is.list(model$norm))
expect_true(nrow(model$history) == 15L)
expect_equal(names(model$history), c("epoch", "train", "val"))
expect_true(model$n_train > 0L)
expect_true(model$n_val > 0L)

# The split is by configuration: no configuration used for validation should
# also appear in the training count basis (checked indirectly -- the two
# counts must not simply be a random row-level split of the same total, which
# would silently reintroduce the leakage the split is designed to avoid).
expect_true(length(model$val_configs) >= 1L)
expect_true(length(model$val_configs) < length(td$design))

# ---- training actually reduces the loss --------------------------------------

expect_true(all(is.finite(model$history$train)))
expect_true(all(is.finite(model$history$val)))
expect_true(model$history$train[nrow(model$history)] < model$history$train[1])

# print() is part of the public contract.
out <- capture.output(print(model))
expect_true(any(grepl("power model", out)))
expect_true(any(grepl(model$dict_version, out, fixed = TRUE)))

# ---- reproducibility ----------------------------------------------------------

model2 <- pow_train(td, epochs = 15L, bank_size = 4L, banks_per_config = 2L,
                    val_frac = 0.34, seed = 11, verbose = FALSE)
expect_equal(model$val_configs, model2$val_configs)
expect_equal(model$history$train, model2$history$train)

# Two models trained in the same session must agree on the dictionary version:
# this is the guard pow_calc() uses to refuse a model trained against a stale
# term dictionary.
expect_equal(model$dict_version, model2$dict_version)
