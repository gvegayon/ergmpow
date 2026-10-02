# Generated using AI (Claude). Not yet reviewed by a human.
#
# Generate empirical-power training data by simulating multilevel ERGMs.
#
# This is the expensive half of the package. Every fit is cached by a hash of
# its exact inputs, so interrupting this script and re-running it costs only the
# work not yet done. Delete the cache directory to force a clean run.
#
#   Rscript data-raw/01-generate-training-data.R [preset] [cores] [cluster]
#
# By default replicates run in `cores` forked processes on this machine. With
# the third argument `cluster` they run on a PSOCK cluster of `cores` workers
# instead, which also works on Windows. To use an HPC system, replace the
# `parallel::makeCluster()` call below with whatever builds your cluster (for
# example `parallelly::makeClusterMPI()`, or `parallel::makePSOCKcluster()` over
# the hosts of a job allocation) and pass `cluster`. Workers need the package
# INSTALLED (`R CMD INSTALL .`), not just loaded here, plus ergm, ergm.multi
# and callr; and `cache/` must be on a file system they all see. Results do not
# depend on the number of workers.
#
# Budgets on 5 cores (smoke measured; the others extrapolated, see ?pow_preset):
#   smoke   6 configs x 15 reps x {5,10,20,40}           ~7 min
#   small  30 configs x 30 reps x {5,10,15,20,30,50}     ~2 h
#   full  150 configs x 60 reps x {5..100, 12 points}    ~65 h

suppressMessages(devtools::load_all(quiet = TRUE))

args   <- commandArgs(trailingOnly = TRUE)
preset <- if (length(args) >= 1L) args[[1L]] else "smoke"
cores  <- if (length(args) >= 2L) as.integer(args[[2L]]) else 5L

options(ergmpow.cores = cores)

cl <- NULL
if (length(args) >= 3L && identical(args[[3L]], "cluster")) {
  if (!requireNamespace("ergmpow", quietly = TRUE)) {
    stop("A cluster needs ergmpow installed on the workers: R CMD INSTALL .")
  }
  cl <- parallel::makeCluster(cores)
  # `.libPaths` is a closure, so shipping it would only change a copy; wrap it.
  set_libs <- function(p) .libPaths(p)
  environment(set_libs) <- globalenv()
  parallel::clusterCall(cl, set_libs, .libPaths())
}

cache_dir <- file.path("cache", preset)
out_rds   <- file.path("data-raw", sprintf("training-data-%s.rds", preset))
out_csv   <- file.path("data-raw", sprintf("training-data-%s.csv", preset))

cfg    <- pow_preset(preset)
design <- pow_training_design(preset, seed = 20260911L)
E      <- attr(design, "E")
n_grid <- attr(design, "n_grid")

message(sprintf(
  "ergmpow | preset '%s': %d configs x %d reps x %d sample sizes = %d fits on %d %s",
  preset, length(design), E, length(n_grid), length(design) * E * length(n_grid),
  cores, if (is.null(cl)) "cores" else "cluster workers"))
message("cache: ", normalizePath(cache_dir, mustWork = FALSE))

t_start <- Sys.time()
rows <- list()
meta <- list()

for (cf in design) {

  t0 <- Sys.time()
  res <- tryCatch(
    pow_empirical(cf$prior, cf$spec, n_grid = n_grid, E = E,
                  cache_dir = cache_dir, cl = cl, seed = 1000L + cf$id),
    error = function(e) e
  )
  elapsed <- as.numeric(Sys.time() - t0, units = "secs")

  if (inherits(res, "error")) {
    message(sprintf("  config %2d/%d FAILED after %5.0fs: %s",
                    cf$id, length(design), elapsed, conditionMessage(res)))
    next
  }

  res$config <- cf$id
  rows[[length(rows) + 1L]] <- res

  # Everything the feature stage needs about this design point, so it does not
  # have to re-derive it from the fits.
  meta[[length(meta) + 1L]] <- data.frame(
    config      = cf$id,
    directed    = cf$directed,
    size_min    = cf$prior$size$args$min,
    size_max    = cf$prior$size$args$max,
    density_min = cf$prior$density$args$min,
    density_max = cf$prior$density$args$max,
    terms       = paste(sort(names(cf$spec$theta)), collapse = "+"),
    fail_rate   = attr(res, "fail_rate"),
    secs        = elapsed,
    stringsAsFactors = FALSE
  )

  message(sprintf(
    "  config %2d/%d  %-10s %-34s  fail %4.1f%%  %5.0fs",
    cf$id, length(design), ifelse(cf$directed, "directed", "undirected"),
    paste(sort(names(cf$spec$theta)), collapse = "+"),
    100 * attr(res, "fail_rate"), elapsed))
}

if (!length(rows)) stop("No configuration produced usable results.")

power_tbl <- do.call(rbind, rows)
meta_tbl  <- do.call(rbind, meta)

# The effect size each power estimate belongs to, so the table is self-contained.
power_tbl <- merge(power_tbl, meta_tbl[, c("config", "directed", "size_min",
                                           "size_max", "density_min", "density_max")],
                   by = "config", all.x = TRUE)

theta_of <- do.call(rbind, lapply(design, function(cf) {
  data.frame(config = cf$id, key = names(cf$spec$theta),
             theta = unname(cf$spec$theta), stringsAsFactors = FALSE)
}))
power_tbl <- merge(power_tbl, theta_of, by = c("config", "key"), all.x = TRUE)

out <- list(
  preset = preset, design = design, power = power_tbl, meta = meta_tbl,
  E = E, n_grid = n_grid, generated = Sys.time(),
  dict_version = ergmpow:::POW_DICT_VERSION
)
saveRDS(out, out_rds)
utils::write.csv(power_tbl, out_csv, row.names = FALSE)

# The `smoke` preset is small (well under 100 KB) and is what the package's
# own \donttest{} examples train against, so a copy ships in inst/extdata/
# where it becomes part of the installed package. data-raw/ itself is listed
# in .Rbuildignore and is not shipped -- it holds the reproducibility script
# and the full-size archival output.
if (identical(preset, "smoke")) {
  extdata_dir <- file.path("inst", "extdata")
  dir.create(extdata_dir, recursive = TRUE, showWarnings = FALSE)
  file.copy(out_rds, file.path(extdata_dir, "training-data-smoke.rds"),
            overwrite = TRUE)
  message("Copied to inst/extdata/training-data-smoke.rds for use in examples.")
}

if (!is.null(cl)) parallel::stopCluster(cl)

total <- as.numeric(Sys.time() - t_start, units = "mins")
message(sprintf("\nDone in %.1f min. %d configs, %d power estimates -> %s",
                total, nrow(meta_tbl), nrow(power_tbl), out_rds))
message(sprintf("Overall convergence-failure rate: %.1f%%",
                100 * mean(meta_tbl$fail_rate)))

# A quick look at whether power behaves: it must rise with sample size.
message("\nPower by sample size (mean over configs and terms):")
print(round(tapply(power_tbl$power, power_tbl$n, mean), 3))
