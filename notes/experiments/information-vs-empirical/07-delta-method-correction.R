# Generated using AI (Claude). Not yet reviewed by a human.
#
# Run from this directory: Rscript 07-delta-method-correction.R
#
# The Wald statistic is W = sqrt(n) f(theta_hat) with f(theta) = theta_k / sigma_k(theta),
# where sigma_k(theta)^2 = [I(theta)^{-1}]_kk is the per-unit asymptotic variance.
# By the delta method, under the true theta*,
#   W ~ N( sqrt(n) f(theta*), tau^2 ),  tau^2 = grad f' V grad f,  V = I(theta*)^{-1},
#   grad f = e_k / sigma_k - theta_k grad sigma_k / sigma_k^2.
# tau = 1 when sigma_k does not change with theta. The first-order formula assumes
# tau = 1; the corrected one is Phi((lambda - z) / tau) (correct-sign rejections).
# Applied to both logistic-regression experiments (01 and 06).
z <- qnorm(0.975); N <- 400000

correct <- function(beta, k, X, emp) {
  info <- function(b) { p <- plogis(X %*% b); crossprod(X * sqrt(as.numeric(p * (1 - p)))) / nrow(X) }
  sig <- function(b) sqrt(solve(info(b))[k, k])
  V <- solve(info(beta)); s <- sig(beta)
  h <- 1e-4
  g <- vapply(seq_along(beta), function(j) { e <- replace(numeric(length(beta)), j, h)
    (sig(beta + e) - sig(beta - e)) / (2 * h) }, numeric(1))      # grad sigma_k
  a <- replace(numeric(length(beta)), k, 1 / s) - beta[k] * g / s^2  # grad f
  tau <- sqrt(as.numeric(t(a) %*% V %*% a))
  out <- data.frame(n = emp$n, empirical = emp$empirical, mc_se = emp$mc_se)
  lam <- sqrt(out$n) * abs(beta[k]) / s
  out$first_order <- pnorm(lam - z)
  out$corrected <- pnorm((lam - z) / tau)
  attr(out, "tau") <- tau
  out
}

# Experiment 06: large effect.
set.seed(1)
X6 <- cbind(1, rbinom(N, 1, 0.2), rnorm(N))
r6 <- correct(c(-2.5, 1.2, 0.3), 2L, X6, readRDS("data/large_effect_null_vs_truth.rds"))

# Experiment 01: small effects, terms b1 and b2.
set.seed(2)
x1 <- rnorm(N); X1 <- cbind(1, x1, 0.6 * x1 + 0.8 * rnorm(N), rbinom(N, 1, 0.3))
e1 <- readRDS("data/logit_power_10x.rds")
r1 <- lapply(c(b1 = 2L, b2 = 3L), function(k) correct(c(-1, 0.25, 0.15, 0), k, X1,
  e1[e1$term == c("", "b1", "b2")[k], ]))

options(digits = 3, width = 120)
show <- function(r, label) {
  cat(sprintf("\n== %s: tau = %.3f ==\n", label, attr(r, "tau")))
  print(r, row.names = FALSE)
  cat(sprintf("mean |first_order - empirical| = %.4f, mean |corrected - empirical| = %.4f\n",
              mean(abs(r$first_order - r$empirical)), mean(abs(r$corrected - r$empirical))))
}
show(r6, "Large effect (06), coefficient of x")
show(r1$b1[r1$b1$n >= 120, ], "Small effects (01), b1, n >= 120"); show(r1$b2[r1$b2$n >= 120, ], "Small effects (01), b2, n >= 120")
saveRDS(list(large = r6, small = r1), "data/delta_method_correction.rds")
