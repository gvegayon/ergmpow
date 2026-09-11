# Generated using AI (Claude). Not yet reviewed by a human.

iso <- ergmpow:::pow_isotonic
inv <- ergmpow:::pow_invert_curve

# ---- isotonic smoothing -----------------------------------------------------

n <- c(5, 10, 20, 40)

# Already monotone: left untouched.
expect_equal(iso(n, c(0.1, 0.3, 0.6, 0.9)), c(0.1, 0.3, 0.6, 0.9))

# Power is monotone in sample size; a noisy estimate of it is not. The
# smoothing must impose the monotonicity the underlying quantity has.
sm <- iso(n, c(0.3, 0.2, 0.8, 0.75))
expect_true(all(diff(sm) >= 0))
expect_equal(sm, c(0.25, 0.25, 0.775, 0.775))

# Output stays a probability.
expect_true(all(iso(n, c(0.9, 0.1, 0.5, 0.2)) >= 0))
expect_true(all(iso(n, c(0.9, 0.1, 0.5, 0.2)) <= 1))

# Degenerate input.
expect_equal(iso(5, 0.4), 0.4)

# Order of the input must not matter: sample sizes are sorted internally.
expect_equal(iso(c(40, 5, 20, 10), c(0.9, 0.1, 0.6, 0.3)),
             c(0.9, 0.1, 0.6, 0.3))

# ---- inversion: the three censoring regimes ---------------------------------

# A curve crossing every target inside the grid.
r <- inv(n, c(0.21, 0.48, 0.79, 0.97), targets = c(0.5, 0.9))
expect_equal(nrow(r), 2L)
expect_true(all(r$censor == "interval"))
# Target 0.5 is crossed between n=10 (0.48) and n=20 (0.79).
expect_equal(r$lo[1], log(10))
expect_equal(r$hi[1], log(20))
expect_true(r$point[1] > log(10) && r$point[1] < log(20))
# Target 0.9 between n=20 and n=40.
expect_equal(r$lo[2], log(20))
expect_equal(r$hi[2], log(40))

# Already powered at the smallest sample size tried: all that is known is an
# upper bound. Inventing a point label here would teach the model a number the
# data never contained.
rl <- inv(n, c(0.97, 0.98, 0.99, 1.00), targets = c(0.8))
expect_equal(rl$censor, "left")
expect_equal(rl$lo, -Inf)
expect_equal(rl$hi, log(5))
expect_true(is.na(rl$point))

# Never reaching the target by the largest sample size: a lower bound only.
rr <- inv(n, c(0.01, 0.02, 0.05, 0.10), targets = c(0.8))
expect_equal(rr$censor, "right")
expect_equal(rr$lo, log(40))
expect_equal(rr$hi, Inf)
expect_true(is.na(rr$point))

# Exactly at the target counts as reached.
re <- inv(n, c(0.1, 0.8, 0.9, 0.95), targets = c(0.8))
expect_equal(re$censor, "interval")
expect_equal(re$hi, log(10))

# ---- required sample size is monotone in target power -----------------------

rm <- inv(n, c(0.21, 0.48, 0.79, 0.97), targets = ergmpow:::POW_TARGETS)
fin <- rm[rm$censor == "interval", ]
expect_true(all(diff(fin$point) >= 0))
expect_true(all(diff(fin$lo) >= 0))

# ---- pow_build_labels -------------------------------------------------------

power <- rbind(
  data.frame(config = 1, key = "nodematch", n = n, power = c(.2,.5,.8,.95), E_eff = 30),
  data.frame(config = 1, key = "edges",     n = n, power = c(1,1,1,1),      E_eff = 30),
  data.frame(config = 2, key = "gwesp",     n = n, power = c(.05,.1,.2,.3), E_eff = 30)
)
lab <- ergmpow:::pow_build_labels(power, targets = c(0.8, 0.9))

# edges is a baseline: essentially always significant, so it would flood the
# training set with left-censored labels carrying no signal.
expect_false("edges" %in% lab$key)
expect_equal(sort(unique(lab$key)), c("gwesp", "nodematch"))
expect_equal(sort(unique(lab$config)), c(1, 2))
expect_equal(nrow(lab), 4L)     # 2 terms x 2 targets

# The weak gwesp curve never reaches 0.8, so both of its labels are right-censored.
g <- lab[lab$key == "gwesp", ]
expect_true(all(g$censor == "right"))
expect_true(all(is.infinite(g$hi)))

# Bounds are always ordered, whatever the censoring.
expect_true(all(lab$lo < lab$hi))

expect_error(ergmpow:::pow_build_labels(power[power$key == "edges", ]), "No rows left")
