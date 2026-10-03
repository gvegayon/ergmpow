# Generated using AI (Claude). Not yet reviewed by a human.
#
# Run from this directory: Rscript <script>.R

options(digits = 3, width = 160)
emp <- readRDS("data/small_v2_per_network_fit.rds")$power                 # empirical, new estimator (PR #16)
base <- readRDS("data/ergm_information_baseline.rds")            # information-matrix SE per (config, key, n)
z <- qnorm(0.975)
m <- merge(emp, base[, c("config", "key", "n", "theta", "se_pred")], by = c("config", "key", "n"))
lam <- abs(m$theta) / m$se_pred
# Same rule as the empirical labels: rejection with the correct sign (alpha if theta = 0).
m$info <- ifelse(m$theta == 0, 0.05, pnorm(lam - z))
m$mc_se <- sqrt(pmax(m$power * (1 - m$power), 1 / (4 * m$E_eff)) / m$E_eff)
m$diff <- m$info - m$power
m$z_mc <- m$diff / m$mc_se
cat("cells:", nrow(m), " configs:", length(unique(m$config)), "\n\n")

cat("== By term and n: mean power over configurations ==\n")
t1 <- aggregate(cbind(empirical = power, info = info, abs_diff = abs(diff)) ~ key + n, m, mean)
t1$cells <- aggregate(power ~ key + n, m, length)$power
print(t1[order(t1$key, t1$n), ], row.names = FALSE)

cat("\n== By term: overall ==\n")
t2 <- do.call(rbind, lapply(split(m, m$key), function(g) data.frame(term = g$key[1], cells = nrow(g),
  mean_abs_diff = mean(abs(g$diff)), max_abs_diff = max(abs(g$diff)), mean_signed_diff = mean(g$diff),
  share_within_2mcse = mean(abs(g$z_mc) <= 2), se_ratio_fit_over_info = median(g$mean_se / g$se_pred))))
print(t2, row.names = FALSE)

cat("\n== By n: overall ==\n")
print(aggregate(cbind(mean_abs_diff = abs(diff), mean_signed_diff = diff, within_2mcse = abs(z_mc) <= 2) ~ n, m, mean), row.names = FALSE)

cat("\n== Cells with power strictly between 0.05 and 0.95 (where the comparison is informative) ==\n")
mid <- m[m$power > 0.05 & m$power < 0.95, ]
cat("cells:", nrow(mid), " mean |diff|:", mean(abs(mid$diff)), " within 2 MC SE:", mean(abs(mid$z_mc) <= 2), "\n")
print(head(mid[order(-abs(mid$diff)), c("config", "key", "n", "theta", "power", "info", "diff", "E_eff", "mc_se")], 12), row.names = FALSE)
saveRDS(m, "data/ergm_comparison.rds")
