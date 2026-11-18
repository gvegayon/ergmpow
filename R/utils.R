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
#'   one such as from \pkg{snow}). Overrides `ncores`.
#' @param ncores Number of forked processes when `cl` is `NULL`. One runs
#'   sequentially.
#' @return A list of the same length as `X`.
#' @noRd
pow_lapply <- function(X, FUN, ..., cl = NULL, ncores = 1L) {
  if (!is.null(cl)) return(parallel::parLapplyLB(cl, X, FUN, ...))
  if (ncores <= 1L || .Platform$OS.type == "windows") {
    return(lapply(X, FUN, ...))
  }
  parallel::mclapply(X, FUN, ..., mc.cores = ncores)
}
