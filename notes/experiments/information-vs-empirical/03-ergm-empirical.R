# Generated using AI (Claude). Not yet reviewed by a human.
#
# Run from this directory: Rscript <script>.R

# Small preset on the per-network conditional estimator (PR #16). Same design
# seed as the first run (data/small_v1_pooled_fit.rds), so the configurations are identical
# and the two sets of labels can be compared. About 6.4 hours on 10 cores.
suppressMessages(devtools::load_all("../../..", quiet = TRUE))
options(ergmpow.cores = 10L)
design <- pow_training_design("small", seed = 1)
E <- attr(design, "E"); n_grid <- attr(design, "n_grid")
cache <- "cache"   # not committed
rows <- list(); kept <- list(); failed <- list()
for (cfg in design) {
  t0 <- Sys.time()
  res <- tryCatch(pow_empirical(cfg$prior, cfg$spec, n_grid = n_grid, E = E, cache_dir = cache),
                  error = function(e) conditionMessage(e))
  if (is.character(res)) { failed[[as.character(cfg$id)]] <- res; message("config ", cfg$id, " FAILED: ", res); next }
  kept[[length(kept) + 1L]] <- cfg
  rows[[length(rows) + 1L]] <- data.frame(config = cfg$id, key = res$key, n = res$n, power = res$power,
    E_eff = res$E_eff, mean_se = res$mean_se, stringsAsFactors = FALSE)
  message(sprintf("config %d of %d done in %.1f min (fail rate %.3f)", cfg$id, length(design),
                  as.numeric(difftime(Sys.time(), t0, units = "mins")), attr(res, "fail_rate")))
  td <- structure(list(design = kept, power = do.call(rbind, rows)), failed = failed, class = "pow_training_data")
  saveRDS(td, "data/small_v2_per_network_fit.rds")
}
message("finished")
