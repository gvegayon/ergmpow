# Generated using AI (Claude). Not yet reviewed by a human.
#
# Run from this directory: Rscript <script>.R

# Empirical power vs information-matrix power for a logistic regression.
# Model: logit P(y = 1) = b0 + b1*x1 + b2*x2 + b3*x3
# "Prior" on the design (what a researcher would assume before collecting data):
#   x1 ~ N(0, 1)
#   x2 = 0.6*x1 + 0.8*N(0, 1)        (corr(x1, x2) = 0.6: collinear, like ERGM terms)
#   x3 ~ Bernoulli(0.3)              (binary covariate)
# True effects: b0 = -1, b1 = 0.25, b2 = 0.15, b3 = 0 (a null effect, to check size).
RNGkind("L'Ecuyer-CMRG"); set.seed(20261003)
library(parallel); cores <- 5L
beta  <- c(b0 = -1, b1 = 0.25, b2 = 0.15, b3 = 0)
alpha <- 0.05; z <- qnorm(1 - alpha / 2)
draw_x <- function(n) { x1 <- rnorm(n); x2 <- 0.6 * x1 + 0.8 * rnorm(n); x3 <- rbinom(n, 1, 0.3)
  cbind(b0 = 1, b1 = x1, b2 = x2, b3 = x3) }
n_grid <- c(30, 60, 120, 250, 500, 1000)
E <- 40000  # replicates per sample size for the empirical power

## 1. Empirical power: simulate data, fit, count rejections (same rule as ergmpow:
##    reject H0: b_k = 0 with the correct sign; for b_k = 0 any rejection counts).
emp <- do.call(rbind, lapply(n_grid, function(n) {
  chunk <- function(k) {
  rej <- matrix(NA, k, 4, dimnames = list(NULL, names(beta)))
  for (e in seq_len(k)) {
    X <- draw_x(n); y <- rbinom(n, 1, plogis(X %*% beta))
    f <- suppressWarnings(glm.fit(X, y, family = binomial()))
    if (!f$converged) next
    V <- tryCatch(chol2inv(qr.R(f$qr)), error = function(e) NULL); if (is.null(V)) next
    est <- f$coefficients[c(1:4)]; se <- sqrt(diag(V))
    zz <- est / se
    rej[e, ] <- abs(zz) > z & (beta == 0 | sign(est) == sign(beta))
  }
  rej }
  rej <- do.call(rbind, mclapply(rep(E / cores, cores), chunk, mc.cores = cores, mc.set.seed = TRUE))
  data.frame(n = n, term = names(beta)[-1], empirical = colMeans(rej[, -1], na.rm = TRUE),
             mc_se = sqrt(colMeans(rej[, -1], na.rm = TRUE) * (1 - colMeans(rej[, -1], na.rm = TRUE)) / colSums(!is.na(rej[, -1]))))
}))

## 2. Information-matrix power, computed the way the ERGM baseline is:
##    draw "setups" (covariate rows) from the prior, and for each one simulate the
##    response repeatedly and take the covariance of the sufficient statistic
##    s = x * y. Average over setups = information per observation.
n_setup <- 200000; m <- 50
Xs <- draw_x(n_setup)
idx <- split(seq_len(n_setup), rep(seq_len(cores), length.out = n_setup))
I_sim <- Reduce(`+`, mclapply(idx, function(ii) {
  acc <- matrix(0, 4, 4)
  for (i in ii) { ys <- rbinom(m, 1, plogis(sum(Xs[i, ] * beta))); acc <- acc + cov(outer(ys, Xs[i, ])) }
  acc }, mc.cores = cores, mc.set.seed = TRUE)) / n_setup
## Closed form for comparison: E[p(1-p) x x'].
p <- plogis(Xs %*% beta); I_exact <- crossprod(Xs * sqrt(as.numeric(p * (1 - p)))) / n_setup

power_from_I <- function(I, n, signed = TRUE) {
  se <- sqrt(diag(solve(n * I)))[-1]; lam <- abs(beta[-1]) / se
  ifelse(beta[-1] == 0, 2 * pnorm(-z),                     # size under the null
         if (signed) pnorm(lam - z) else pnorm(lam - z) + pnorm(-lam - z))
}
an <- do.call(rbind, lapply(n_grid, function(n) data.frame(n = n, term = names(beta)[-1],
  info_sim = power_from_I(I_sim, n), info_exact = power_from_I(I_exact, n),
  se_info = sqrt(diag(solve(n * I_sim)))[-1])))

res <- merge(emp, an, by = c("n", "term")); res <- res[order(res$term, res$n), ]
res$diff <- res$info_sim - res$empirical
options(digits = 3, width = 140)
cat("Simulated vs closed-form information (max relative difference):",
    max(abs(I_sim - I_exact) / abs(I_exact)), "\n\n")
print(res, row.names = FALSE)
cat("\nMean |info_sim - empirical| for n >= 120:", mean(abs(res$diff[res$n >= 120])),
    " | for n = 30:", mean(abs(res$diff[res$n == 30])), "\n")
saveRDS(res, "data/logit_power_10x.rds")
