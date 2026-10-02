# Generated using AI (Claude). Not yet reviewed by a human.

#' Default value for `NULL`
#'
#' Returns `y` when `x` is `NULL`, otherwise `x`.
#'
#' @param x,y Any R objects.
#' @return `x` unless it is `NULL`, in which case `y`.
#' @noRd
`%||%` <- function(x, y) if (is.null(x)) y else x

#' Stable hash of an arbitrary R object
#'
#' Used to build cache keys for simulated/fitted design points. The object is
#' serialised without the version header (so the digest does not change across R
#' releases) and reduced to an MD5 digest.
#'
#' We deliberately avoid a dependency on \pkg{digest} for a prototype;
#' [tools::md5sum()] is part of base R. Cache-key construction happens once per
#' ERGM fit, which takes seconds, so the temporary file is not a bottleneck.
#'
#' @param x An R object.
#' @return A length-one character vector: 32 hexadecimal characters.
#' @noRd
pow_hash <- function(x) {
  raw <- serialize(x, connection = NULL, version = 3, xdr = FALSE)
  # Drop the serialisation header, which embeds the R version.
  raw <- raw[-seq_len(min(14L, length(raw)))]
  f <- tempfile(fileext = ".bin")
  on.exit(unlink(f), add = TRUE)
  writeBin(raw, f)
  unname(tools::md5sum(f))
}

#' Parallel `lapply` over forked processes or a user-supplied cluster
#'
#' With no cluster this is a thin wrapper around [parallel::mclapply()], which
#' forks the current session: cheap, but limited to one machine, and on Windows
#' it silently falls back to a sequential `lapply`. ERGM fitting is the
#' bottleneck in this package and each fit is single-threaded by design (the
#' `ergm` control is set to `parallel = 0`), so parallelism is applied at the
#' outer loop only.
#'
#' With a cluster, work is handed out with [parallel::parLapplyLB()], one task at
#' a time to whichever worker is free, so uneven task durations (fits range from
#' a second to minutes) do not leave workers idle. This works with any cluster
#' that `parallel` can drive, which is what makes it usable on an HPC system and
#' on Windows.
#'
#' @param X A vector or list to iterate over.
#' @param FUN Function applied to each element.
#' @param ... Further arguments passed to `FUN`.
#' @param cl Optional cluster from [parallel::makeCluster()] (or a compatible
#'   one such as from \pkg{snow}). Overrides `mc.cores`.
#' @param mc.cores Number of forked processes when `cl` is `NULL`. Defaults to
#'   the `ergmpow.cores` option, which itself defaults to 5.
#' @return A list of the same length as `X`.
#' @noRd
pow_lapply <- function(X, FUN, ..., cl = NULL, mc.cores = pow_cores()) {
  if (!is.null(cl)) return(parallel::parLapplyLB(cl, X, FUN, ...))
  if (mc.cores <= 1L || .Platform$OS.type == "windows") {
    return(lapply(X, FUN, ...))
  }
  parallel::mclapply(X, FUN, ..., mc.cores = mc.cores)
}

#' Number of cores used by ergmpow
#'
#' Defaults to five, overridable with `options(ergmpow.cores = ...)`.
#'
#' Two guards matter. `R CMD check` (and CRAN) refuse more than two simultaneous
#' worker processes and signal this through `_R_CHECK_LIMIT_CORES_`; ignoring it
#' makes every parallel example fail the check. The result is also capped at the
#' number of cores actually present, so a stale option cannot ask for more
#' workers than the machine has.
#'
#' @return A positive integer.
#' @noRd
pow_cores <- function() {
  n <- getOption("ergmpow.cores", NULL)
  if (is.null(n)) {
    n <- if (nzchar(Sys.getenv("_R_CHECK_LIMIT_CORES_"))) 2L else 5L
  }
  avail <- tryCatch(parallel::detectCores(), error = function(e) 1L)
  if (!is.finite(avail) || avail < 1L) avail <- 1L
  max(1L, min(as.integer(n), as.integer(avail)))
}

#' Is a working libtorch installation available?
#'
#' Everything in the machine-learning half of the package needs libtorch, which
#' \pkg{torch} downloads on first use rather than at install time. Examples and
#' tests are guarded on this so the package checks cleanly where libtorch is
#' absent.
#'
#' The check is `torch::torch_is_installed()`, and any error from it (for
#' instance \pkg{torch} itself not being installed) counts as `FALSE`. It only
#' looks: it never downloads libtorch or has any other side effect, so it is safe
#' to call anywhere. The simulation functions ([pow_sim_networks()], [pow_fit()],
#' [pow_empirical()]) do not need it.
#'
#' @return `TRUE` if a working libtorch is installed, otherwise `FALSE`.
#' @export
#' @examples
#' pow_torch_available()
pow_torch_available <- function() {
  isTRUE(tryCatch(torch::torch_is_installed(), error = function(e) FALSE))
}

#' Abort unless libtorch is available
#'
#' @param what Character. Name of the operation requiring torch, used in the
#'   error message.
#' @return Invisibly `TRUE`; called for its side effect.
#' @noRd
pow_require_torch <- function(what = "This operation") {
  if (!pow_torch_available()) {
    stop(
      what, " requires a working 'libtorch' installation. ",
      "Run torch::install_torch() and try again.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}
