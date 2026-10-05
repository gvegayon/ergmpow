# Generated using AI (Claude). Not yet reviewed by a human.
#
# Run from this directory: Rscript 05-null-vs-alternative-information.R
#
# Which information enters the power of the Wald test? Compares, for the logistic
# regression of 01-logit-power.R, the empirical power with two formulas:
#   (A) information at the true parameter only:  Phi(|b| / SE1 - z)
#   (B) null information in the critical value:   Phi((|b| - z * SE0) / SE1)
# where SE1 uses I(beta) and SE0 uses I(beta with b_k = 0). (B) is the form that
# arises when the test's standard error is computed under the null.
set.seed(1)
beta <- c(b0 = -1, b1 = 0.25, b2 = 0.15, b3 = 0); z <- qnorm(0.975)
N <- 400000
x1 <- rnorm(N); x2 <- 0.6 * x1 + 0.8 * rnorm(N); x3 <- rbinom(N, 1, 0.3)
X <- cbind(1, x1, x2, x3)
info <- function(b) { p <- plogis(X %*% b); crossprod(X * sqrt(as.numeric(p * (1 - p)))) / N }
I1 <- info(beta)
emp <- readRDS("data/logit_power_10x.rds")
out <- list()
for (k in 2:3) {
  b0 <- beta; b0[k] <- 0; I0 <- info(b0)
  for (n in sort(unique(emp$n))) {
    se1 <- sqrt(solve(n * I1)[k, k]); se0 <- sqrt(solve(n * I0)[k, k])
    e <- emp[emp$n == n & emp$term == names(beta)[k], ]
    out[[length(out) + 1]] <- data.frame(term = names(beta)[k], n = n, SE1 = se1, SE0 = se0,
      empirical = e$empirical, mc_se = e$mc_se,
      A_true_info = pnorm(abs(beta[k]) / se1 - z),
      B_null_in_critical = pnorm((abs(beta[k]) - z * se0) / se1))
  }
}
r <- do.call(rbind, out); rownames(r) <- NULL
options(digits = 3, width = 140); print(r)
cat("\nMean |A - empirical| (n >= 120):", mean(abs(r$A_true_info - r$empirical)[r$n >= 120]),
    "\nMean |B - empirical| (n >= 120):", mean(abs(r$B_null_in_critical - r$empirical)[r$n >= 120]), "\n")
saveRDS(r, "data/null_vs_alternative.rds")
