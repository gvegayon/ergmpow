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

#' Parallel `lapply` over a cluster
#'
#' Work is handed out with [parallel::parLapplyLB()], one task at a time to
#' whichever worker is free, so uneven task durations (fits range from a second
#' to minutes) do not leave workers idle. With no cluster and `ncores` above one,
#' a cluster of that many local workers is made and stopped on exit; with
#' neither, the work runs sequentially. A user's cluster can be any that
#' `parallel` can drive, which is what makes it usable on an HPC system.
#'
#' Either way the workers are made ready first, see `pow_cluster_ready()`.
#'
#' @param X A vector or list to iterate over.
#' @param FUN Function applied to each element.
#' @param ... Further arguments passed to `FUN`.
#' @param cl Optional cluster from [parallel::makeCluster()] (or a compatible
#'   one such as from \pkg{snow}). Overrides `ncores`.
#' @param ncores Number of local workers to start when `cl` is `NULL`. One runs
#'   sequentially.
#' @return A list of the same length as `X`.
#' @noRd
pow_lapply <- function(X, FUN, ..., cl = NULL, ncores = 1L) {
  if (is.null(cl) && ncores > 1L) {
    cl <- parallel::makeCluster(ncores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
  }
  if (is.null(cl)) return(lapply(X, FUN, ...))
  pow_cluster_ready(cl)
  parallel::parLapplyLB(cl, X, FUN, ...)
}

#' Make sure the workers of a cluster can run ergmpow code
#'
#' Tasks sent to a worker carry the package's namespace by name, so the worker
#' has to be able to load \pkg{ergmpow}. This makes that so, or says why not:
#'
#' 1. The workers get the caller's library paths, since a worker starts from
#'    the defaults and would miss a library added with `.libPaths()`.
#' 2. If \pkg{ergmpow} is not loaded on a worker yet, it is, from the installed
#'    package. When the caller has \pkg{ergmpow} from source with
#'    `devtools::load_all()`, the workers load that same source instead, so they
#'    run the code being developed and not an older installed copy.
#'
#' `pow_cluster_ready()` does this for a cluster from \pkg{parallel};
#' `pow_backend_ready()` for a \pkg{parabar} backend, whose workers live in a
#' background session and are reached through `parabar::evaluate()`.
#'
#' @param cl A cluster.
#' @param backend A \pkg{parabar} backend.
#' @return The cluster or backend, invisibly.
#' @noRd
pow_cluster_ready <- function(cl) {
  if (!inherits(cl, "cluster")) {
    stop("`cl` must be a cluster made with parallel::makeCluster(), or NULL.",
         call. = FALSE)
  }
  ok <- parallel::clusterCall(
    cl,
    pow_worker_setup(),
    .libPaths(),
    pow_dev_path()
  )
  pow_check_workers(unlist(ok))
  invisible(cl)
}

#' @rdname pow_cluster_ready
#' @noRd
pow_backend_ready <- function(backend) {
  setup <- pow_worker_setup()
  lib   <- .libPaths()
  src   <- pow_dev_path()
  parabar::export(backend, c("setup", "lib", "src"), environment())
  ok <- parabar::evaluate(backend, setup(lib, src))
  pow_check_workers(unlist(ok))
  invisible(backend)
}

#' What a worker runs to be able to use ergmpow
#'
#' Lives in the base environment: a function that carried this package's
#' namespace would need ergmpow loaded to arrive at all, which is what this sets
#' up. Returns whether ergmpow is loaded when it is done.
#' @noRd
pow_worker_setup <- function() {
  setup <- function(lib, src) {
    .libPaths(lib)
    if (isNamespaceLoaded("ergmpow")) return(TRUE)
    tryCatch({
      if (is.null(src)) {
        requireNamespace("ergmpow", quietly = TRUE)
      } else {
        pkgload::load_all(src, quiet = TRUE)
        TRUE
      }
    }, error = function(e) FALSE)
  }
  environment(setup) <- baseenv()
  setup
}

#' Source directory of ergmpow when it is loaded with `devtools::load_all()`,
#' otherwise `NULL`.
#' @noRd
pow_dev_path <- function() {
  if (isNamespaceLoaded("pkgload") && pkgload::is_dev_package("ergmpow")) {
    getNamespaceInfo("ergmpow", "path")
  }
}

#' @noRd
pow_check_workers <- function(ok) {
  if (!all(ok)) {
    stop("The workers cannot load 'ergmpow'. Install it where they can find ",
         "it, or start them with the same library paths as this session.",
         call. = FALSE)
  }
}

#' Evaluate an expression under a seed, then restore the random numbers
#'
#' @param seed Integer seed.
#' @param expr Expression to evaluate.
#' @return The value of `expr`. The caller's `.Random.seed` (or its absence) is
#'   put back afterwards.
#' @noRd
pow_with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv())
  on.exit(if (had) {
    assign(".Random.seed", old, envir = globalenv())
  } else {
    rm(".Random.seed", envir = globalenv())
  })
  set.seed(seed)
  expr
}
