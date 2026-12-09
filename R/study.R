# Generated using AI (Claude). Not yet reviewed by a human.

# Published studies -----------------------------------------------------------

pow_effect_cols <- c("effect", "hypothesis", "observed", "result", "term",
                     "n", "estimate", "se")

#' Describe a published ERGM study as a power analysis
#'
#' A `pow_study` collects what is needed to compute the power a published ERGM
#' study had: the population of networks it sampled ([pow_net_prior()]), the
#' model it fit with the published estimates as effect sizes ([pow_spec()]),
#' and the effects it reported, null and significant. [pow_study_power()] then
#' computes the power of each effect. The studies bundled with the package, in
#' [pow_studies], are built with this function, and so can yours.
#'
#' A study holds a single prior and a single specification, so one
#' `pow_study` is one model of one paper. When a paper fits several models, or
#' the same model to different networks (boys' and girls', large and small
#' schools), make one study for each and give each a `label`. A study that `ergmpow` cannot compute, for instance because its
#' hypothesis is about a network-level moderator, has no `prior` and no `spec`,
#' and its effects no `term`.
#'
#' @param citation Character. The paper(s), e.g. `"Lubbers (2003)"`.
#' @param doi Character vector of DOIs.
#' @param design Character. The networks the study used.
#' @param effects A data frame with one row per published effect and columns
#'   `effect` (a label), `hypothesis`, `observed` (the result as published)
#'   and `result` (`"null"` or `"significant"`); and optionally `term` (the
#'   statistic of `spec` the effect is tested on, as [pow_curve()] names it,
#'   e.g. `"nodematch.gender"`), `n` (the number of networks the estimate
#'   pools), and the published `estimate` and `se`. Missing optional columns
#'   are filled with `NA`. An effect with a `term` needs an `n`.
#' @param prior A [pow_net_prior()], or `NULL` if the study cannot be computed.
#' @param spec A one-sided formula for [pow_spec()], or a `pow_spec`, with the
#'   published estimates as effect sizes. `NULL` if the study cannot be
#'   computed. A `prior` needs a `spec` and the other way around.
#' @param label Character. What distinguishes this study from others built
#'   from the same paper, e.g. `"boys' networks"`. `NULL` if none.
#' @param journal Character. The journal, or `NULL`.
#' @param data Character. Where the data are, if they are available, or
#'   `NULL`.
#' @param note Character. Why the study cannot be computed, or a caveat, or
#'   `NULL`.
#' @param assumptions Character vector of the values the paper does not report
#'   and the study assumes.
#'
#' @return An object of class `pow_study`, a list with the arguments as
#'   elements and `spec` as a `pow_spec`.
#'
#' @seealso [pow_study_power()] for the power of each effect, [pow_studies]
#'   for the studies bundled with the package.
#'
#' @examples
#' lawyers <- pow_study(
#'   citation = "Snijders, Pattison, Robins & Handcock (2006)",
#'   doi      = "10.1111/j.1467-9531.2006.00176.x",
#'   design   = "Collaboration among the 36 partners of a law firm.",
#'   prior    = pow_net_prior(
#'     size             ~ 36,
#'     mean_degree      ~ 6.4,
#'     node('office')   ~ categorical(c(0.6, 0.3, 0.1)),
#'     conditional      = TRUE
#'   ),
#'   spec     = ~ 0.567 * nodematch('office') + 0.61 * gwesp(log(3), fixed = TRUE),
#'   effects  = data.frame(
#'     effect     = "Same office",
#'     hypothesis = "Partners in the same office collaborate",
#'     observed   = "0.567 (0.103)",
#'     result     = "significant",
#'     term       = "nodematch.office",
#'     n          = 1,
#'     estimate   = 0.567,
#'     se         = 0.103
#'   )
#' )
#' lawyers
#'
#' # Combine with the bundled studies:
#' c(pow_studies, lawyers = lawyers)
#' @export
pow_study <- function(
    citation,
    doi,
    design,
    effects,
    prior       = NULL,
    spec        = NULL,
    label       = NULL,
    journal     = NULL,
    data        = NULL,
    note        = NULL,
    assumptions = character()
) {
  is_string <- function(x) is.character(x) && length(x) == 1L && !is.na(x)
  is_opt_string <- function(x) is.null(x) || is_string(x)
  who <- if (is_string(citation)) {
    paste0("Study \"", citation, if (is_opt_string(label) && !is.null(label))
      paste0(": ", label), "\"")
  } else "Study"
  fail <- function(...) stop(who, ": ", ..., call. = FALSE)

  if (!is_string(citation)) fail("`citation` must be a single string.")
  if (!is.character(doi) || !length(doi)) {
    fail("`doi` must be a character vector of DOIs.")
  }
  if (!is_string(design)) fail("`design` must be a single string.")
  for (nm in c("label", "journal", "data", "note")) {
    if (!is_opt_string(get(nm))) fail("`", nm, "` must be a single string or NULL.")
  }
  if (!is.character(assumptions)) {
    fail("`assumptions` must be a character vector.")
  }

  # Prior and specification come together or not at all.
  if (is.null(prior) != is.null(spec)) {
    fail("give both `prior` and `spec`, or neither (a study ergmpow cannot ",
         "compute).")
  }
  if (!is.null(prior) && !inherits(prior, "pow_net_prior")) {
    fail("`prior` must be a pow_net_prior(), not ", class(prior)[1L], ".")
  }
  if (!is.null(spec)) {
    if (inherits(spec, "formula")) {
      spec <- tryCatch(pow_spec(spec), error = function(e) {
        fail("`spec` does not build: ", conditionMessage(e))
      })
    } else if (!inherits(spec, "pow_spec")) {
      fail("`spec` must be a one-sided formula or a pow_spec().")
    }
  }

  effects <- pow_check_effects(effects, computable = !is.null(spec), fail)

  structure(
    list(
      citation    = citation,
      label       = label,
      journal     = journal,
      doi         = doi,
      design      = design,
      data        = data,
      note        = note,
      assumptions = assumptions,
      prior       = prior,
      spec        = spec,
      effects     = effects
    ),
    class = "pow_study"
  )
}

#' Check and complete the effects table of a study
#' @noRd
pow_check_effects <- function(effects, computable, fail) {
  if (!is.data.frame(effects) || !nrow(effects)) {
    fail("`effects` must be a data frame with at least one row.")
  }
  required <- c("effect", "hypothesis", "observed", "result")
  missing <- setdiff(required, names(effects))
  if (length(missing)) {
    fail("`effects` lacks column(s) ", paste0("`", missing, "`", collapse = ", "),
         ".")
  }
  extra <- setdiff(names(effects), pow_effect_cols)
  if (length(extra)) {
    fail("`effects` has unknown column(s) ",
         paste0("`", extra, "`", collapse = ", "), "; allowed are ",
         paste0("`", pow_effect_cols, "`", collapse = ", "), ".")
  }
  defaults <- list(term = NA_character_, n = NA_real_, estimate = NA_real_,
                   se = NA_real_)
  for (nm in names(defaults)) {
    if (!nm %in% names(effects)) effects[[nm]] <- defaults[[nm]]
  }
  for (nm in c(required, "term")) effects[[nm]] <- as.character(effects[[nm]])
  for (nm in c("n", "estimate", "se")) effects[[nm]] <- as.numeric(effects[[nm]])

  bad <- !effects$result %in% c("null", "significant")
  if (any(bad)) {
    fail("`result` must be \"null\" or \"significant\"; row(s) ",
         paste(which(bad), collapse = ", "), " are not.")
  }
  has_term <- !is.na(effects$term)
  if (any(has_term) && !computable) {
    fail("effects have a `term` but the study has no `spec`.")
  }
  bad_n <- has_term & !(is.finite(effects$n) & effects$n >= 1)
  if (any(bad_n)) {
    fail("effect(s) ", paste(which(bad_n), collapse = ", "),
         " have a `term` but no number of networks `n` >= 1.")
  }
  effects <- effects[, pow_effect_cols]
  rownames(effects) <- NULL
  effects
}

#' Can `ergmpow` compute a study?
#' @noRd
pow_study_computable <- function(x) !is.null(x$spec) && any(!is.na(x$effects$term))

#' @export
print.pow_study <- function(x, ...) {
  title <- x$citation
  if (!is.null(x$label)) title <- paste0(title, ": ", x$label)
  cat("A published ERGM study: ", title, "\n", sep = "")
  if (!is.null(x$journal)) cat("  ", x$journal, "\n", sep = "")
  cat("  doi: ", paste(x$doi, collapse = ", "), "\n", sep = "")
  wrap <- function(label, text) {
    initial <- paste0("  ", label)
    cat(paste(strwrap(text, width = getOption("width") - 2L,
                      initial = initial, exdent = nchar(initial)),
              collapse = "\n"), "\n", sep = "")
  }
  wrap("Design: ", x$design)
  if (!is.null(x$data)) wrap("Data: ", x$data)
  if (!is.null(x$note)) wrap("Note: ", x$note)
  if (length(x$assumptions)) {
    cat("  Assumptions:\n")
    for (a in x$assumptions) wrap("  - ", a)
  }
  if (is.null(x$spec)) {
    cat("  Not computable with ergmpow.\n")
  } else {
    cat(paste0("  ", utils::capture.output(print(x$prior))), sep = "\n")
    cat(paste0("  ", utils::capture.output(print(x$spec))), sep = "\n")
  }
  cat("  Effects:\n")
  eff <- x$effects[, c("effect", "result", "term", "n", "estimate", "se")]
  cat(paste0("  ", utils::capture.output(print(eff, row.names = FALSE))),
      sep = "\n")
  invisible(x)
}

#' @export
summary.pow_study <- function(object, ...) {
  data.frame(
    citation      = object$citation,
    label         = if (is.null(object$label)) NA_character_ else object$label,
    computable    = pow_study_computable(object),
    null          = sum(object$effects$result == "null"),
    significant   = sum(object$effects$result == "significant"),
    stringsAsFactors = FALSE
  )
}

#' @export
as.data.frame.pow_study <- function(x, ...) {
  cbind(
    citation = x$citation,
    label    = if (is.null(x$label)) NA_character_ else x$label,
    x$effects,
    stringsAsFactors = FALSE
  )
}

# Lists of studies ------------------------------------------------------------

#' Lists of published studies
#'
#' [pow_studies] is a `pow_study_list`, a named list of [pow_study()] objects.
#' Subsetting with `[` keeps the class, `c()` combines studies and lists of
#' studies into one, and `summary()` and `as.data.frame()` give one row per
#' study and one row per effect.
#'
#' @param x,object A `pow_study_list`, or for `c()` a `pow_study` or
#'   `pow_study_list`.
#' @param i Indices or names of the studies to keep.
#' @param ... For `c()`, more studies or lists of studies, named when they are
#'   single studies. Ignored otherwise.
#'
#' @return `[` and `c()` return a `pow_study_list`. `summary()` returns a data
#'   frame with one row per study: its `id` (the name in the list),
#'   `citation`, `label`, whether it is `computable`, and its number of `null`
#'   and `significant` effects. `as.data.frame()` returns the effects of every
#'   study, with the study's `id`, `citation` and `label` first.
#'
#' @examples
#' summary(pow_studies)
#' head(as.data.frame(pow_studies))
#' pow_studies[c("lubbers2007_boys", "lubbers2007_girls")]
#' @name pow_study_list
NULL

#' Build a `pow_study_list` from a named list of studies
#' @noRd
new_pow_study_list <- function(x) {
  nm <- names(x)
  if (length(x) && (is.null(nm) || any(is.na(nm) | !nzchar(nm)))) {
    stop("Every study in a list of studies needs a name.", call. = FALSE)
  }
  if (anyDuplicated(nm)) {
    stop("Study names must be unique; duplicated: ",
         paste(unique(nm[duplicated(nm)]), collapse = ", "), ".", call. = FALSE)
  }
  ok <- vapply(x, inherits, logical(1), "pow_study")
  if (!all(ok)) {
    stop("Not a pow_study: ", paste(nm[!ok], collapse = ", "), ".",
         call. = FALSE)
  }
  structure(x, class = "pow_study_list")
}

#' @rdname pow_study_list
#' @export
`[.pow_study_list` <- function(x, i) new_pow_study_list(unclass(x)[i])

#' Flatten studies and lists of studies into one named list
#' @noRd
pow_combine_studies <- function(...) {
  args <- list(...)
  nm <- names(args)
  if (is.null(nm)) nm <- rep("", length(args))
  out <- list()
  for (k in seq_along(args)) {
    a <- args[[k]]
    if (inherits(a, "pow_study_list")) {
      out <- c(out, unclass(a))
    } else if (inherits(a, "pow_study")) {
      if (!nzchar(nm[k])) {
        stop("Name each single study when combining, e.g. ",
             "`c(pow_studies, mine = my_study)`.", call. = FALSE)
      }
      out <- c(out, stats::setNames(list(a), nm[k]))
    } else {
      stop("Can only combine pow_study and pow_study_list objects, not ",
           class(a)[1L], ".", call. = FALSE)
    }
  }
  new_pow_study_list(out)
}

#' @rdname pow_study_list
#' @export
c.pow_study_list <- function(x, ...) pow_combine_studies(x, ...)

#' @rdname pow_study_list
#' @export
c.pow_study <- function(...) pow_combine_studies(...)

#' @export
print.pow_study_list <- function(x, ...) {
  s <- summary(x)
  # Papers are counted by DOI: one entry can cite several papers, such as two
  # analyses of the same data.
  n_papers <- length(unique(tolower(unlist(lapply(x, `[[`, "doi")))))
  cat(nrow(s), " entries from ", n_papers,
      " published ERGM papers (", sum(s$computable),
      " models computable with ergmpow)\n", sep = "")
  if (!nrow(s)) return(invisible(x))
  title <- ifelse(is.na(s$label), s$citation,
                  paste0(s$citation, ": ", s$label))
  counts <- sprintf("%d null, %d significant%s", s$null, s$significant,
                    ifelse(s$computable, "", " (not computable)"))
  id <- formatC(s$id, width = -max(nchar(s$id)))
  room <- max(20L, getOption("width") - nchar(id[1L]) - 4L)
  title <- ifelse(nchar(title) > room,
                  paste0(substr(title, 1L, room - 3L), "..."), title)
  cat(paste0("  ", id, "  ", title, "\n",
             strrep(" ", nchar(id[1L]) + 4L), counts), sep = "\n")
  invisible(x)
}

#' @rdname pow_study_list
#' @export
summary.pow_study_list <- function(object, ...) {
  out <- do.call(rbind, lapply(unclass(object), summary))
  out <- cbind(id = names(object), out, stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}

#' @rdname pow_study_list
#' @export
as.data.frame.pow_study_list <- function(x, ...) {
  out <- do.call(rbind, lapply(names(x), function(id) {
    cbind(id = id, as.data.frame(x[[id]]), stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  out
}

# Power -----------------------------------------------------------------------

#' Power of the effects of published studies
#'
#' For each effect a [pow_study()] reports, computes the power the study had
#' to detect it, taking the published estimate as the effect size, and the
#' number of networks of the same kind it would need for a target power. The
#' information matrix is computed once per study with [pow_information()];
#' [pow_curve()] gives the power at the effect's own number of networks `n`,
#' and [pow_calc()] the number needed.
#'
#' @param x A [pow_study()] or a [pow_study_list], such as [pow_studies].
#' @param pow Target power for `n_required`.
#' @param alpha Significance level of the two-sided Wald test.
#' @param ... Passed to [pow_information()]: `n_setups` (the number of sampled
#'   networks), `n_draws`, `burnin`,
#'   `interval`.
#'
#' @return The effects, as from `as.data.frame(x)`, with three more columns:
#'   `power` at the effect's `n`, `se_ergmpow` (the standard error `ergmpow`
#'   predicts at that `n`, to set beside the published `se`), and `n_required`
#'   (the number of networks for power `pow`). All three are `NA` for effects
#'   `ergmpow` cannot compute.
#'
#' @examples
#' \donttest{
#' pow_study_power(
#'   pow_studies$snijders2006,
#'   n_setups = 4, n_draws = 10, burnin = 2000
#' )
#' }
#' @export
pow_study_power <- function(x, pow = 0.8, alpha = 0.05, ...) {
  stopifnot(is.numeric(pow), length(pow) == 1L, pow > 0, pow < 1)
  if (inherits(x, "pow_study_list")) {
    out <- do.call(rbind, lapply(names(x), function(id) {
      cbind(id = id, pow_study_power(x[[id]], pow = pow, alpha = alpha, ...),
            stringsAsFactors = FALSE)
    }))
    rownames(out) <- NULL
    return(out)
  }
  if (!inherits(x, "pow_study")) {
    stop("`x` must be a pow_study() or a pow_study_list, not ", class(x)[1L],
         ".", call. = FALSE)
  }

  out <- as.data.frame(x)
  out$power <- out$se_ergmpow <- out$n_required <- NA_real_
  out <- out[, c(setdiff(names(out), c("power", "se_ergmpow", "n_required")),
                 "power", "se_ergmpow", "n_required")]
  todo <- which(!is.na(out$term))
  if (!length(todo)) return(out)

  info <- pow_information(x$prior, x$spec, ...)
  req <- pow_calc(info, pow = pow, alpha = alpha)
  unknown <- setdiff(out$term[todo], req$term)
  if (length(unknown)) {
    stop("Study \"", x$citation, "\": effect term(s) ",
         paste0("`", unknown, "`", collapse = ", "),
         " are not statistics of its model, which has ",
         paste0("`", req$term, "`", collapse = ", "), ".", call. = FALSE)
  }
  for (i in todo) {
    pc <- pow_curve(info, n = out$n[i], alpha = alpha)
    pc <- pc[pc$term == out$term[i], ]
    out$power[i]      <- pc$power
    out$se_ergmpow[i] <- pc$se
    out$n_required[i] <- req$n[req$term == out$term[i]]
  }
  out
}
