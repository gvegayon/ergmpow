# Generated using AI (Claude). Not yet reviewed by a human.
#
# Run from this directory: Rscript <script>.R

# Information-matrix power for the 30 configurations of the `small` preset.
# Note: the power_pred column it writes uses the two-sided formula; 04 recomputes
# it with the correct-sign rule from se_pred.

suppressMessages(devtools::load_all("../../..", quiet = TRUE))
td <- readRDS("data/small_v1_pooled_fit.rds")   # only its design (priors, specs) is used

# Per-network information about theta: within-network covariance of the model's
# statistics, averaged over draws of (size, density, attributes) from the prior.
within_cov <- function(prior, spec, n_draw = 40L, m = 25L, burnin = 20000L) {
  sim <- pow_sim_formula(spec); k <- length(spec$theta)
  covs <- list()
  for (i in seq_len(n_draw)) {
    size <- pow_draw_sizes(prior, 1L); dens <- pow_draw_density(prior, 1L)
    nd <- if (prior$directed) size * (size - 1) else size * (size - 1) / 2
    base <- pow_random_graph(size, round(dens * nd), prior$directed, pow_draw_attrs(prior, size))
    env <- new.env(parent = baseenv()); env$base <- base
    frm <- as.formula(paste("base", paste(deparse(sim$formula), collapse = "")), env = env)
    st <- tryCatch(suppressMessages(suppressWarnings(ergm::simulate_formula(
      frm, coef = sim$coef, nsim = m, constraints = ~edges,
      control = ergm::control.simulate.formula(MCMC.burnin = burnin), output = "stats"))),
      error = function(e) NULL)
    if (is.null(st)) next
    st <- as.matrix(st)[, colnames(st) != "edges", drop = FALSE]
    if (ncol(st) != k) next
    covs[[length(covs) + 1L]] <- stats::cov(st)
  }
  if (!length(covs)) return(NULL)
  Reduce(`+`, covs) / length(covs)
}

res <- list()
for (cfg in td$design) {
  t0 <- Sys.time()
  V <- within_cov(cfg$prior, cfg$spec)
  if (is.null(V)) next
  keys <- names(cfg$spec$theta)   # simulation order == term order
  p <- td$power[td$power$config == cfg$id, ]
  for (j in seq_len(nrow(p))) {
    Iinv <- tryCatch(solve(V * p$n[j]), error = function(e) NULL)
    se <- if (is.null(Iinv)) NA else sqrt(Iinv[match(p$key[j], keys), match(p$key[j], keys)])
    th <- cfg$spec$theta[[p$key[j]]]
    pw <- if (is.na(se)) NA else pnorm(abs(th) / se - qnorm(0.975)) + pnorm(-abs(th) / se - qnorm(0.975))
    res[[length(res) + 1L]] <- data.frame(config = cfg$id, key = p$key[j], n = p$n[j],
      theta = th, se_pred = se, power_pred = pw, power_obs = p$power[j], E_eff = p$E_eff[j])
  }
  cat("config", cfg$id, "done in", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s\n")
}
r <- do.call(rbind, res); saveRDS(r, "data/ergm_information_baseline.rds")
ok <- is.finite(r$power_pred)
cat("\nrows:", nrow(r), " usable:", sum(ok), "\n")
cat("cor(pred, obs):", cor(r$power_pred[ok], r$power_obs[ok]), "\n")
cat("MAE:", mean(abs(r$power_pred[ok] - r$power_obs[ok])), "\n")
ce <- function(y, p) { p <- pmin(pmax(p, 1e-3), 1 - 1e-3); -(y*log(p) + (1-y)*log(1-p)) }
w <- r$E_eff[ok]; cat("weighted BCE:", sum(ce(r$power_obs[ok], r$power_pred[ok]) * w) / sum(w), "\n")
cat("constant-mean BCE:", sum(ce(r$power_obs[ok], mean(r$power_obs[ok])) * w) / sum(w), "\n")
print(aggregate(cbind(abs_err = abs(power_pred - power_obs)) ~ key, r[ok, ], mean))
