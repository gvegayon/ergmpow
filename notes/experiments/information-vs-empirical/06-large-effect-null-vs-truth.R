# Generated using AI (Claude). Not yet reviewed by a human.
#
# Run from this directory: Rscript 06-large-effect-null-vs-truth.R
#
# A logistic regression where the information under the null and at the truth
# differ a lot, to separate the two power formulas that 05 could not:
#   A: Phi(sqrt(n)|b| / sigma1 - z)                (Wald, SE at the estimate)
#   B: Phi((sqrt(n)|b| - z * sigma0) / sigma1)     (Wald, SE under the null)
# Model: logit P(y = 1) = -2.5 + 1.2 * x + 0.3 * w, x ~ Bernoulli(0.2), w ~ N(0, 1).
# Setting the coefficient of x to zero roughly halves p(1 - p) for the exposed
# group, so sigma0 / sigma1 is far from one.
RNGkind("L'Ecuyer-CMRG"); set.seed(20261005)
library(parallel); cores <- 5L
beta <- c(b0 = -2.5, bx = 1.2, bw = 0.3); k <- 2L; z <- qnorm(0.975)
draw_x <- function(n) cbind(1, rbinom(n, 1, 0.2), rnorm(n))
N <- 400000; Xb <- draw_x(N)
info <- function(b) { p <- plogis(Xb %*% b); crossprod(Xb * sqrt(as.numeric(p * (1 - p)))) / N }
b0 <- beta; b0[k] <- 0
s1 <- sqrt(solve(info(beta))[k, k]); s0 <- sqrt(solve(info(b0))[k, k])
cat(sprintf("sigma under the null / at the truth: %.3f\n\n", s0 / s1))
E <- 20000; n_grid <- c(60, 100, 150, 250, 400)
res <- do.call(rbind, lapply(n_grid, function(n) {
  rej <- unlist(mclapply(rep(E / cores, cores), function(m) vapply(seq_len(m), function(i) {
    X <- draw_x(n); y <- rbinom(n, 1, plogis(X %*% beta))
    f <- suppressWarnings(glm.fit(X, y, family = binomial()))
    if (!f$converged) return(NA)
    se <- sqrt(chol2inv(qr.R(f$qr))[k, k]); est <- f$coefficients[k]
    abs(est / se) > z && sign(est) == sign(beta[k])
  }, logical(1)), mc.cores = cores, mc.set.seed = TRUE))
  p <- mean(rej, na.rm = TRUE)
  data.frame(n = n, empirical = p, mc_se = sqrt(p * (1 - p) / sum(!is.na(rej))),
             A_truth = pnorm(sqrt(n) * abs(beta[k]) / s1 - z),
             B_null_in_critical = pnorm((sqrt(n) * abs(beta[k]) - z * s0) / s1))
}))
options(digits = 3); print(res, row.names = FALSE)
cat("\nMean |A - empirical|:", mean(abs(res$A_truth - res$empirical)),
    "\nMean |B - empirical|:", mean(abs(res$B_null_in_critical - res$empirical)), "\n")
saveRDS(res, "data/large_effect_null_vs_truth.rds")
