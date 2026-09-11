# Generated using AI (Claude). Not yet reviewed by a human.

# Tests exercise the user-facing API only; internal helpers (pow_hash(),
# pow_cores(), pow_lapply(), pow_require_torch(), `%||%`) are covered
# indirectly through the exported functions that call them. See AGENTS.md.

# ---- pow_torch_available ----------------------------------------------------

available <- pow_torch_available()

expect_true(is.logical(available))
expect_equal(length(available), 1L)
expect_false(is.na(available))

# The guard is side-effect free, so repeated calls must agree.
expect_identical(pow_torch_available(), available)
