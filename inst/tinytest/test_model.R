# Generated using AI (Claude). Not yet reviewed by a human.
#
# The neural half of the package. Everything here needs libtorch, which `torch`
# downloads on first use rather than at install time, so the file exits cleanly
# where it is absent.

if (!pow_torch_available()) exit_file("libtorch not available")

suppressMessages(library(torch))
torch_manual_seed(11)

Tn <- nrow(ergmpow:::POW_TERMS_DF)
NP <- length(ergmpow:::POW_PROBE_NAMES)
ND <- length(ergmpow:::POW_DESIGN_NAMES)
P  <- length(ergmpow:::POW_TARGETS)
b  <- 6L; K <- 5L

mk <- function() ergmpow:::pow_net_module(
  n_terms = Tn, n_probes = NP, n_design = ND, n_targets = P,
  d_model = 32L, n_heads = 4L, n_layers = 2L, dropout = 0)

inputs <- function(mask = NULL) list(
  term_idx  = torch_arange(1, Tn, dtype = torch_long())$unsqueeze(1)$expand(c(b, Tn)),
  term_val  = torch_randn(c(b, Tn, 3)),
  term_mask = if (is.null(mask)) (torch_rand(c(b, Tn)) > 0.4)$to(dtype = torch_float()) else mask,
  design    = torch_randn(c(b, ND)),
  probes    = torch_randn(c(b, K, NP)),
  probe_mask = torch_ones(c(b, K))
)

m <- mk(); m$eval()
x <- inputs()
out <- with_no_grad(m(x$term_idx, x$term_val, x$term_mask, x$design, x$probes, x$probe_mask))

# ---- shapes -----------------------------------------------------------------

expect_equal(dim(out$mu), c(b, Tn, P))
expect_equal(dim(out$log_sd), c(b, Tn, P))
expect_true(all(is.finite(as.array(out$mu))))

# ---- monotonicity is structural, not learned --------------------------------

# The head emits cumulative positive increments, so the required sample size
# cannot fall as the target power rises -- at initialisation, after training,
# or on inputs the model has never seen. This is the property that makes the
# whole curve usable rather than merely the fitted points.
mu <- as.array(out$mu)
incs <- apply(mu, c(1, 2), function(v) min(diff(v)))
expect_true(all(incs >= 0))

# Still true on extreme inputs.
xw <- inputs()
xw$term_val <- xw$term_val * 100
xw$design <- xw$design * 100
mw <- as.array(with_no_grad(m(xw$term_idx, xw$term_val, xw$term_mask,
                              xw$design, xw$probes, xw$probe_mask))$mu)
expect_true(all(apply(mw, c(1, 2), function(v) min(diff(v))) >= 0))

# ---- set encoder is permutation invariant -----------------------------------

# A sample of networks has no order; a representation that depended on one
# would be fitting noise.
enc <- ergmpow:::pow_set_encoder(NP, 32L); enc$eval()
pr <- torch_randn(c(1, K, NP)); msk <- torch_ones(c(1, K))
a <- as.array(with_no_grad(enc(pr, msk)))
perm <- torch_tensor(as.integer(c(3, 1, 5, 2, 4)), dtype = torch_long())
bperm <- as.array(with_no_grad(enc(pr[, perm, ], msk)))
expect_true(max(abs(a - bperm)) < 1e-5)

# Padding must not leak into the pooled representation: a bank of 3 real
# networks must encode the same whether or not it is padded out to 5.
pr3 <- torch_randn(c(1, 3, NP))
full <- as.array(with_no_grad(enc(pr3, torch_ones(c(1, 3)))))
padded_probes <- torch_cat(list(pr3, torch_randn(c(1, 2, NP)) * 50), dim = 2)
padded_mask <- torch_tensor(matrix(c(1, 1, 1, 0, 0), nrow = 1), dtype = torch_float())
padded <- as.array(with_no_grad(enc(padded_probes, padded_mask)))
expect_true(max(abs(full - padded)) < 1e-4)

# ---- censored loss ----------------------------------------------------------

nll <- ergmpow:::pow_censored_nll
ones <- torch_ones(c(b, Tn, P))
zeros <- torch_zeros(c(b, Tn, P))

# A label spanning the whole line says nothing, and must cost nothing.
expect_true(as.numeric(nll(zeros, zeros,
                           torch_full(c(b, Tn, P), -Inf),
                           torch_full(c(b, Tn, P), Inf), ones)) < 1e-5)

# A prediction centred on the interval must beat one far outside it.
lo <- torch_full(c(b, Tn, P), -0.5); hi <- torch_full(c(b, Tn, P), 0.5)
near <- as.numeric(nll(zeros, zeros, lo, hi, ones))
far  <- as.numeric(nll(torch_full(c(b, Tn, P), 8), zeros, lo, hi, ones))
expect_true(near < far)

# Left censoring (n* <= L) must favour predictions below L.
Lo <- torch_full(c(b, Tn, P), -Inf); Hi <- torch_full(c(b, Tn, P), 0)
below <- as.numeric(nll(torch_full(c(b, Tn, P), -3), zeros, Lo, Hi, ones))
above <- as.numeric(nll(torch_full(c(b, Tn, P),  3), zeros, Lo, Hi, ones))
expect_true(below < above)

# Right censoring (n* > R) must favour predictions above R.
Lo2 <- torch_full(c(b, Tn, P), 0); Hi2 <- torch_full(c(b, Tn, P), Inf)
expect_true(as.numeric(nll(torch_full(c(b, Tn, P), 3), zeros, Lo2, Hi2, ones)) <
            as.numeric(nll(torch_full(c(b, Tn, P), -3), zeros, Lo2, Hi2, ones)))

# Zero weight masks an entry out entirely.
expect_true(as.numeric(nll(torch_full(c(b, Tn, P), 50), zeros, lo, hi, zeros)) < 1e-5)

# ---- gradients flow and stay finite -----------------------------------------

m2 <- mk(); m2$train()
x2 <- inputs()
o2 <- m2(x2$term_idx, x2$term_val, x2$term_mask, x2$design, x2$probes, x2$probe_mask)
w2 <- x2$term_mask$unsqueeze(3)$expand(c(b, Tn, P))
l2 <- nll(o2$mu, o2$log_sd, torch_full(c(b, Tn, P), 1.5),
          torch_full(c(b, Tn, P), 3.0), w2)
l2$backward()

grads <- vapply(m2$parameters, function(p)
  if (is.null(p$grad)) NA_real_ else as.numeric(p$grad$abs()$sum()), numeric(1))
expect_true(all(is.finite(grads)))
expect_true(sum(grads) > 0)

# Infinite bounds must not produce NaN gradients: Inf - Inf in the CDF
# difference would poison the whole backward pass.
m3 <- mk(); m3$train()
o3 <- m3(x2$term_idx, x2$term_val, x2$term_mask, x2$design, x2$probes, x2$probe_mask)
l3 <- nll(o3$mu, o3$log_sd, torch_full(c(b, Tn, P), -Inf),
          torch_full(c(b, Tn, P), 2.0), w2)
l3$backward()
g3 <- vapply(m3$parameters, function(p)
  if (is.null(p$grad)) NA_real_ else as.numeric(p$grad$abs()$sum()), numeric(1))
expect_false(any(is.nan(g3)))
