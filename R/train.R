# Generated using AI (Claude). Not yet reviewed by a human.

# Assembling tensors ----------------------------------------------------------

#' Design-level features
#'
#' The size distribution, density and directedness of a configuration. These
#' matter independently of the sampled networks: two designs can produce similar
#' networks from very different priors.
#' @noRd
POW_DESIGN_NAMES <- c("mean_log_size", "sd_log_size", "min_log_size",
                      "max_log_size", "density", "directed")

#' Build model inputs for one design point
#'
#' @param spec A model specification.
#' @param sizes Integer vector of network sizes in the sample.
#' @param density Realised densities.
#' @param probes Matrix from `pow_features()`.
#' @return A list of plain R arrays, ready to be stacked into a batch.
#' @noRd
pow_design_row <- function(spec, sizes, density, probes) {

  ls <- log(pmax(as.numeric(sizes), 2))
  design <- c(
    mean_log_size = mean(ls),
    sd_log_size   = if (length(ls) > 1L) stats::sd(ls) else 0,
    min_log_size  = min(ls),
    max_log_size  = max(ls),
    density       = mean(density),
    directed      = as.numeric(spec$directed)
  )
  design[!is.finite(design)] <- 0

  enc <- pow_encode_spec(spec)
  theta <- enc[, "theta"]
  # Magnitude carries most of the information about power; sign fixes direction.
  term_val <- cbind(
    theta = theta,
    sign = sign(theta),
    log_abs = log1p(abs(theta))
  )

  list(
    term_val  = term_val,
    term_mask = enc[, "present"],
    design    = design[POW_DESIGN_NAMES],
    probes    = probes
  )
}

#' Stack design rows and labels into padded tensors
#'
#' Network banks differ in size across configurations, so probes are padded to
#' the largest and masked. Padding rather than truncating keeps every simulated
#' network in the training signal.
#'
#' @param rows List of `pow_design_row()` outputs.
#' @param labels Data frame from `pow_build_labels()`, aligned to `rows`.
#' @param targets Power levels.
#' @param norm Optional normalisation constants; computed when `NULL`.
#' @return A list of tensors plus the normalisation used.
#' @noRd
pow_assemble <- function(rows, label_arr, targets = POW_TARGETS, norm = NULL) {

  B <- length(rows)
  Tn <- nrow(rows[[1L]]$term_val)
  NP <- ncol(rows[[1L]]$probes)
  K <- max(vapply(rows, function(r) nrow(r$probes), integer(1)))

  term_val <- array(0, c(B, Tn, 3L))
  term_mask <- array(0, c(B, Tn))
  design <- array(0, c(B, length(POW_DESIGN_NAMES)))
  probes <- array(0, c(B, K, NP))
  probe_mask <- array(0, c(B, K))

  for (i in seq_len(B)) {
    term_val[i, , ] <- rows[[i]]$term_val
    term_mask[i, ] <- rows[[i]]$term_mask
    design[i, ] <- rows[[i]]$design
    k <- nrow(rows[[i]]$probes)
    probes[i, seq_len(k), ] <- rows[[i]]$probes
    probe_mask[i, seq_len(k)] <- 1
  }

  # Standardise continuous inputs. Constants are computed on the training split
  # only and stored with the model, so prediction applies exactly the same
  # transformation; recomputing them at predict time would silently shift the
  # inputs the network sees.
  if (is.null(norm)) {
    # Stack only the real (unpadded) networks. `probes` is (B, K, NP), so a
    # 2-D logical index would silently pick the wrong cells.
    flat <- do.call(rbind, lapply(seq_len(B), function(i) {
      k <- sum(probe_mask[i, ] > 0.5)
      if (k == 0L) return(NULL)
      matrix(probes[i, seq_len(k), ], nrow = k, ncol = NP)
    }))
    norm <- list(
      probe_mean = colMeans(flat),
      probe_sd = pmax(apply(flat, 2L, stats::sd), 1e-6),
      design_mean = colMeans(design),
      design_sd = pmax(apply(design, 2L, stats::sd), 1e-6),
      # Raw ranges, kept so that prediction can tell the user when a question
      # sits outside anything the model was trained on. Without this the model
      # extrapolates silently, which is the failure mode most likely to mislead.
      design_min = apply(design, 2L, min),
      design_max = apply(design, 2L, max)
    )
  }
  for (j in seq_len(NP)) {
    probes[, , j] <- (probes[, , j] - norm$probe_mean[j]) / norm$probe_sd[j]
  }
  for (i in seq_len(B)) {
    pad <- which(probe_mask[i, ] < 0.5)
    if (length(pad)) probes[i, pad, ] <- 0
  }
  for (j in seq_along(POW_DESIGN_NAMES)) {
    design[, j] <- (design[, j] - norm$design_mean[j]) / norm$design_sd[j]
  }

  term_idx <- matrix(rep(seq_len(Tn), each = B), nrow = B)

  list(
    term_idx   = torch::torch_tensor(term_idx, dtype = torch::torch_long()),
    term_val   = torch::torch_tensor(term_val, dtype = torch::torch_float()),
    term_mask  = torch::torch_tensor(term_mask, dtype = torch::torch_float()),
    design     = torch::torch_tensor(design, dtype = torch::torch_float()),
    probes     = torch::torch_tensor(probes, dtype = torch::torch_float()),
    probe_mask = torch::torch_tensor(probe_mask, dtype = torch::torch_float()),
    lo         = torch::torch_tensor(label_arr$lo, dtype = torch::torch_float()),
    hi         = torch::torch_tensor(label_arr$hi, dtype = torch::torch_float()),
    weight     = torch::torch_tensor(label_arr$weight, dtype = torch::torch_float()),
    norm       = norm
  )
}

# Dataset ---------------------------------------------------------------------

#' Build a training dataset from generated power data
#'
#' Each configuration contributes one example per network-bank draw. The bank is
#' resampled from the prior rather than reusing the networks that produced the
#' power estimates, because that is what prediction has available: `pow_calc()`
#' is given a prior and a specification, never a fitted sample. Training on
#' anything richer would leak information the model will not have.
#'
#' Drawing several banks per configuration is deliberate augmentation. The
#' labels are identical across draws, so it teaches the set encoder that the
#' answer should not depend on which particular networks were sampled.
#'
#' @param td Training data as saved by `data-raw/01-generate-training-data.R`.
#' @param bank_size Networks per bank.
#' @param banks_per_config Bank draws per configuration.
#' @param targets Power levels to build labels for.
#' @param seed Random seed.
#'
#' @return A list with `rows`, `label_arr`, `config_id` and `targets`.
#' @noRd
pow_build_dataset <- function(td, bank_size = 8L, banks_per_config = 4L,
                              targets = POW_TARGETS, seed = 1L) {

  set.seed(seed)
  labels <- pow_build_labels(td$power, targets = targets)
  keys <- POW_TERMS_DF$key
  Tn <- length(keys)
  P <- length(targets)

  rows <- list(); los <- list(); his <- list(); wts <- list(); ids <- integer(0)

  for (cf in td$design) {
    lab_c <- labels[labels$config == cf$id, , drop = FALSE]
    if (!nrow(lab_c)) next

    lo <- array(0, c(Tn, P)); hi <- array(0, c(Tn, P)); w <- array(0, c(Tn, P))
    for (r in seq_len(nrow(lab_c))) {
      ti <- match(lab_c$key[r], keys)
      pi <- match(lab_c$target[r], targets)
      if (is.na(ti) || is.na(pi)) next
      lo[ti, pi] <- lab_c$lo[r]
      hi[ti, pi] <- lab_c$hi[r]
      w[ti, pi] <- 1
    }

    for (b in seq_len(banks_per_config)) {
      nets <- tryCatch(
        suppressWarnings(pow_sim_networks(cf$prior, cf$spec, bank_size)),
        error = function(e) NULL
      )
      if (is.null(nets)) next
      probes <- pow_features(nets, attr_name = cf$spec$attr)
      rows[[length(rows) + 1L]] <- pow_design_row(
        cf$spec, attr(nets, "sizes"), attr(nets, "density"), probes)
      los[[length(los) + 1L]] <- lo
      his[[length(his) + 1L]] <- hi
      wts[[length(wts) + 1L]] <- w
      ids <- c(ids, cf$id)
    }
  }

  if (!length(rows)) stop("No usable training examples were built.", call. = FALSE)

  arr <- function(l) array(unlist(l), c(Tn, P, length(l)))
  perm <- function(a) aperm(a, c(3L, 1L, 2L))

  list(
    rows = rows,
    label_arr = list(lo = perm(arr(los)), hi = perm(arr(his)),
                     weight = perm(arr(wts))),
    config_id = ids,
    targets = targets
  )
}

# Training --------------------------------------------------------------------

#' Train the power model
#'
#' Fits the neural network that maps a prior and a model specification onto the
#' number of networks required to reach a target power.
#'
#' The train/validation split is **by configuration, never by row**. Rows from
#' one configuration share simulated networks and identical labels, so splitting
#' at random would put near-duplicates on both sides and report a validation
#' loss that means nothing.
#'
#' @param td Training data from `data-raw/01-generate-training-data.R`.
#' @param epochs Training epochs.
#' @param lr Learning rate.
#' @param d_model,n_heads,n_layers Architecture size.
#' @param bank_size,banks_per_config Passed to the dataset builder.
#' @param val_frac Fraction of configurations held out.
#' @param seed Random seed.
#' @param verbose Print progress.
#'
#' @return An object of class `pow_model`: the fitted module, the normalisation
#'   constants, the term dictionary version, and the training history.
#'
#' @examples
#' \donttest{
#' f <- system.file("extdata", "training-data-smoke.rds", package = "ergmpow")
#' if (pow_torch_available() && nzchar(f)) {
#'   fit <- pow_train(readRDS(f), epochs = 5L, bank_size = 4L,
#'                    banks_per_config = 2L, verbose = FALSE)
#' }
#' }
#' @export
pow_train <- function(td, epochs = 200L, lr = 3e-3,
                      d_model = 64L, n_heads = 4L, n_layers = 2L,
                      bank_size = 8L, banks_per_config = 4L,
                      val_frac = 0.25, seed = 1L, verbose = TRUE) {

  pow_require_torch("Training the power model")
  torch::torch_manual_seed(seed)

  ds <- pow_build_dataset(td, bank_size = bank_size,
                          banks_per_config = banks_per_config, seed = seed)

  # Split by configuration, so no configuration appears on both sides.
  cfgs <- unique(ds$config_id)
  set.seed(seed)
  n_val <- max(1L, round(val_frac * length(cfgs)))
  val_cfg <- sample(cfgs, min(n_val, length(cfgs) - 1L))
  is_val <- ds$config_id %in% val_cfg

  take <- function(idx) {
    list(rows = ds$rows[idx],
         label_arr = lapply(ds$label_arr, function(a) a[idx, , , drop = FALSE]))
  }
  tr <- take(!is_val); va <- take(is_val)

  train_t <- pow_assemble(tr$rows, tr$label_arr, ds$targets, norm = NULL)
  norm <- train_t$norm
  val_t <- pow_assemble(va$rows, va$label_arr, ds$targets, norm = norm)

  model <- pow_net_module(
    n_terms = nrow(POW_TERMS_DF), n_probes = length(POW_PROBE_NAMES),
    n_design = length(POW_DESIGN_NAMES), n_targets = length(ds$targets),
    d_model = d_model, n_heads = n_heads, n_layers = n_layers
  )
  opt <- torch::optim_adamw(model$parameters, lr = lr, weight_decay = 1e-4)
  sched <- torch::lr_cosine_annealing(opt, T_max = epochs)

  fwd <- function(b) model(b$term_idx, b$term_val, b$term_mask,
                           b$design, b$probes, b$probe_mask)
  lossf <- function(out, b) {
    pow_censored_nll(out$mu, out$log_sd, b$lo, b$hi, b$weight)
  }

  history <- data.frame(epoch = integer(0), train = numeric(0), val = numeric(0))
  best <- list(loss = Inf, state = NULL, epoch = 0L)

  for (ep in seq_len(epochs)) {
    model$train()
    opt$zero_grad()
    out <- fwd(train_t)
    l <- lossf(out, train_t)
    l$backward()
    torch::nn_utils_clip_grad_norm_(model$parameters, 1)
    opt$step()
    sched$step()

    model$eval()
    vl <- torch::with_no_grad(as.numeric(lossf(fwd(val_t), val_t)))
    history <- rbind(history, data.frame(epoch = ep, train = as.numeric(l), val = vl))

    if (is.finite(vl) && vl < best$loss) {
      best <- list(loss = vl, epoch = ep,
                   state = lapply(model$state_dict(), function(x) x$clone()))
    }
    if (verbose && (ep %% max(1L, epochs %/% 10L) == 0L || ep == 1L)) {
      message(sprintf("  epoch %4d  train %.4f  val %.4f", ep, as.numeric(l), vl))
    }
  }

  if (!is.null(best$state)) model$load_state_dict(best$state)

  theta_seen <- do.call(rbind, lapply(tr$rows, function(r) r$term_val[, "theta"]))
  theta_range <- rbind(
    min = apply(theta_seen, 2L, min),
    max = apply(theta_seen, 2L, max)
  )
  colnames(theta_range) <- POW_TERMS_DF$key

  structure(
    list(module = model, norm = norm, targets = ds$targets,
         theta_range = theta_range,
         dict_version = POW_DICT_VERSION,
         term_keys = POW_TERMS_DF$key,
         probe_names = POW_PROBE_NAMES, design_names = POW_DESIGN_NAMES,
         history = history, best_epoch = best$epoch, best_val = best$loss,
         n_train = length(tr$rows), n_val = length(va$rows),
         val_configs = val_cfg),
    class = "pow_model"
  )
}

#' @export
print.pow_model <- function(x, ...) {
  cat("ergmpow power model\n")
  cat("  term dictionary : v", x$dict_version, " (", length(x$term_keys), " slots)\n", sep = "")
  cat("  power targets   : ", paste(x$targets, collapse = ", "), "\n", sep = "")
  cat("  training examples: ", x$n_train, " (", x$n_val, " held out)\n", sep = "")
  cat("  best epoch      : ", x$best_epoch,
      sprintf("  validation loss %.4f", x$best_val), "\n", sep = "")
  invisible(x)
}
