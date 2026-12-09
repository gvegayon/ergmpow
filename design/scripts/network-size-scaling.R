# Generated using AI (Claude). Not yet reviewed by a human.
#
# How the information about each term grows with the number of nodes.
#
# For each network size N, estimate the information of one network of exactly
# N nodes and print v_k(N), the k-th diagonal of its inverse: the variance of
# the estimate of term k from one network. If information grew in proportion to
# N, v_k would halve every time N doubles. Supports
# design/power-for-network-size.md. Run from the package root:
#
#   Rscript design/scripts/network-size-scaling.R

suppressMessages(devtools::load_all(quiet = TRUE))

unit_variance <- function(prior, f, n_setups, n_draws, burnin, interval) {
  info <- pow_information(
    prior,
    pow_parse_spec(f[[2L]], env = environment(f)),
    n_setups = n_setups,
    n_draws  = n_draws,
    burnin   = burnin,
    interval = interval
  )
  pow_unit_variance(info$info)[names(info$theta)]
}

report <- function(label, N, v) {
  cat(sprintf(
    "%-10s N = %4d  %s\n", label, N,
    paste(sprintf("%s: %.4g", names(v), v), collapse = "  ")
  ))
}

# 1. Undirected, nodematch + gwesp, both modes; directed mutual, both modes.
set.seed(1)
f_und <- ~ 0.5 * nodematch("g") + 0.5 * gwesp(0.5, fixed = TRUE)
f_dir <- ~ 1 * mutual
for (N in c(25, 50, 100, 200, 400)) {
  args <- list(n_setups = 8, n_draws = 40, burnin = max(20000, 50 * N),
               interval = 1024)
  cond  <- pow_net_prior(size ~ N, mean_degree ~ 4, node("g") ~ bernoulli(0.5))
  calib <- pow_net_prior(size ~ N, mean_degree ~ 4, edges_logn ~ -1,
                         node("g") ~ bernoulli(0.5))
  dcond <- pow_net_prior(size ~ N, mean_degree ~ 4, directed = TRUE)
  dcal  <- pow_net_prior(size ~ N, mean_degree ~ 4, edges_logn ~ -1,
                         directed = TRUE)
  report("cond", N, do.call(unit_variance, c(list(cond, f_und), args)))
  report("calib", N, do.call(unit_variance, c(list(calib, f_und), args)))
  report("dir-cond", N, do.call(unit_variance, c(list(dcond, f_dir), args)))
  report("dir-calib", N, do.call(unit_variance, c(list(dcal, f_dir), args)))
}

# 2. The gwesp flattening is not an MCMC artefact: chains scaled with N.
set.seed(2)
for (N in c(100, 200, 400, 800)) {
  cond <- pow_net_prior(size ~ N, mean_degree ~ 4, node("g") ~ bernoulli(0.5))
  report("long-cond", N, unit_variance(
    cond, f_und,
    n_setups = 6,
    n_draws  = 60,
    burnin   = 400 * N,
    interval = 4 * N
  ))
}
