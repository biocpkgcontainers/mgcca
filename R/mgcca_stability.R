#' Stability of the shared subspace under resampling
#'
#' @description Refits the shared subspace on resamples of the participants and
#'   measures how much it moves. \code{"subsample"} draws random subsets;
#'   \code{"loco"} leaves out one level of \code{group} at a time -- the generic
#'   form of leave-one-cohort-out, for any grouping the user has.
#'
#' @details
#' Two quantities are returned per resample. \code{overlap} is the agreement
#' between the resampled subspace and the reference one, compared \emph{on the
#' participants both contain}. \code{rank_margin} is the ratio of the smallest
#' to the largest singular value of the reference frame restricted to those
#' shared participants (its reciprocal condition number).
#'
#' \strong{The rank margin is not a measure of component separation.} It says
#' whether the comparison is well posed on the people both fits have: if the
#' reference frame becomes near-degenerate once restricted, the overlap is
#' comparing directions that are barely present in the shared set, and a high
#' overlap would mean little. An orthonormal frame has this ratio equal to one,
#' and restricting it to a random share of its rows keeps the ratio near one:
#' being a ratio, it does not shrink with the fraction retained, so a value well
#' below one signals genuine ill-conditioning.
#'
#'   \strong{Why the ridge cannot be zero, and cannot be the fit's.} A block Gram
#'   is \eqn{n \times n} in \emph{participants}, so its rank is at most
#'   \eqn{\min(n, p_j)}, and centring costs one dimension more. A wide block
#'   (\eqn{p_j \gg n}, say methylation) therefore returns rank \eqn{n-1}; a
#'   narrow one (\eqn{p_j < n}, say a clinical table of four columns sitting
#'   beside it) returns rank \eqn{p_j}, which can be far below \eqn{n}. Measured:
#'   \eqn{n=50} with \eqn{p=500} gives rank 49, and \eqn{n=620} with \eqn{p=4}
#'   gives rank 4. So \eqn{(G_j + \lambda I)^{-1}} does not exist at
#'   \eqn{\lambda = 0} in \emph{either} case -- the two simply fail by very
#'   different margins. Inheriting the fit's own \code{lambda} is no better: it
#'   was chosen for a different operator on a different scale. The default rule is
#'   proportional to each block's own mean positive eigenvalue, which is what lets
#'   one number serve a 485,000-column block and a 4-column one in the same fit.
#'
#' \strong{What is measured, and what is not.} Three things are easy to
#' confuse. The stability of the fitted representation in \code{x} itself is
#' not what this function measures: it does not reuse the fit's preprocessing
#' or penalty. What it measures is the stability of a reference operator built
#' here from the source blocks, always standardised over the full sample, with
#' the ridge from this function's own rule (\code{gamma}) unless \code{lambda}
#' is given, and balanced only when \code{balance = TRUE}. A resample changes
#' only the participant set; the standardisation and the ridge stay those of
#' the full sample. Nor is it the resampling procedure reported in the
#' method's paper, which is a full refit that also recomputes the ridge and
#' the centring on every resample. So this measures the stability of the
#' estimated subspace to the sample, not to the whole preprocessing pipeline.
#'
#' \strong{Balanced or unbalanced operator.} With \code{balance = FALSE} (the
#' default) every fit uses the unweighted operator, as in earlier versions.
#' With \code{balance = TRUE} every fit uses the balanced operator described in
#' \code{\link{mgccaSensitivity}}: each block's summand is weighted by its
#' top-\eqn{L} weight before the subspace is taken. This applies to the
#' reference fit and to each resample's fit, and in a resample the ceilings and
#' weights are recomputed from that resample's participants and their
#' availability pattern, so each refit carries its own weights. A block that
#' cannot be balanced in the reference fit stops the call with an error naming
#' it. In a resample the same refusal is recorded as a failed resample, with
#' its message in \code{reason}; no weight is substituted.
#'
#' \strong{Failed resamples.} A resample is marked \code{ok = FALSE}, with its
#' \code{reason}, when its refit stops, and also when its overlap is not
#' defined because the reference frame restricted to the shared participants,
#' or the refit's own frame, has rank below \eqn{L}. Such a resample carries no
#' overlap; \code{summary_metrics} counts it in \code{n_failed} and leaves it
#' out of the overlap and rank-margin summaries.
#'
#' @param x A fitted \code{"mgcca"} object; see \code{\link{mgccaSensitivity}}
#'   for what it must carry. For the \code{print} and \code{plot} methods
#'   documented below, an object of class \code{"mgcca_stability"} instead.
#' @param method \code{"subsample"} (default), \code{"loco"}, or \code{"both"}.
#'   \code{"loco"} requires \code{group}; \code{"subsample"} does not, so the
#'   function is usable with no grouping at all.
#' @param group Grouping over participants, required for \code{"loco"}.
#' @param strata Optional grouping to stratify the subsampling by. Deliberately
#'   separate from \code{group}: leaving out study centres while stratifying
#'   subsamples by sex is a reasonable thing to want, and one argument serving
#'   both roles would make it impossible.
#' @param B Number of subsamples.
#' @param fraction Fraction of participants retained in each subsample.
#' @param seed Optional integer. When supplied, random steps run under this seed
#'   in a local RNG scope that restores the caller's random-number state
#'   afterwards; when \code{NULL} (the default) the current RNG stream is used
#'   as-is. The random step here is the resampling draw. The realised resampling
#'   plan is archived in the result either way, so a run can be reproduced from
#'   what it returns even when no seed was given.
#' @param lambda,gamma Ridge for the layer's operator; see
#'   \code{\link{mgccaSensitivity}}.
#' @param backend,block_size,threads As in \code{\link{mgccaSensitivity}}.
#' @param store If \code{TRUE}, persist under \code{RELIABILITY/}. Default
#'   \code{FALSE}: an analysis function should not write to a user's file
#'   unasked.
#' @param store_name Name of the group under \code{RELIABILITY/} when
#'   \code{store = TRUE}. Default \code{"stability"}. An existing name is
#'   refused rather than overwritten, so a second run with different settings
#'   cannot leave a manifest that no longer describes the data beside it.
#' @param balance If \code{TRUE}, use the balanced operator for the reference
#'   fit and for every resample, recomputing the block weights in each; see
#'   Details. Default \code{FALSE}, the unweighted operator.
#'
#' @return An object of class \code{"mgcca_stability"}: a list with
#'   \item{resamples}{one row per resample, with \code{method}, \code{id},
#'     \code{left_out}, the retained \code{n}, the \code{overlap} with the
#'     reference subspace, the \code{rank_margin}, and \code{ok} / \code{reason}
#'     for resamples whose refit failed or whose overlap is not defined --
#'     reported, never dropped.}
#'   \item{summary_metrics}{one row per method: number of resamples, number
#'     failed, minimum and median overlap, and the minimum rank margin.}
#'   \item{reference}{the reference spectrum \code{mu}, its eigenvalue
#'     \code{gap}, and \code{L}.}
#'   \item{validity}{the gap check on the reference fit.}
#'   \item{plan}{the realised resampling plan, so a run reproduces from what it
#'     returns rather than from a seed plus matching RNG settings.}
#'   \item{balancing}{only when \code{balance = TRUE}: a list of two data
#'     frames. \code{reference} has one row per block with the top-\eqn{L}
#'     \code{ceiling}, the \code{weight} and the numerical \code{rank} of the
#'     block's summand, as in \code{\link{mgccaSensitivity}}. \code{resamples}
#'     has the same columns for every refit that produced a fit, keyed by
#'     \code{method}, \code{id} and \code{block}. A refit that stopped has no
#'     rows there, because no weight was computed for it; a resample whose
#'     overlap is not defined keeps the weights its refit produced.}
#'   \item{settings, groups, provenance, call}{the record of how it was
#'     produced. When \code{store = TRUE} a \code{storage} element records the
#'     HDF5 group written to.}
#' @seealso \code{\link{mgccaSensitivity}} for the query-based companion, and
#'   \code{\link{mgccaSelectLambda}} -- instability is a diagnostic at a
#'   chosen penalty, never the way to choose one.
#' @examples
#' ## A small three-block slice of the shipped cohort. As for
#' ## mgccaSensitivity(), the fit must be file-backed: the resampling refits
#' ## the operator from the SOURCE blocks in HDF5.
#' data(cardiovascular, package = "mgcca")
#' ids <- Reduce(union, list(rownames(X1), rownames(X2), rownames(X3)))[1:120]
#' mk  <- function(d, j = NULL) {
#'     m <- as.matrix(d[rownames(d) %in% ids, , drop = FALSE])
#'     if (!is.null(j)) m <- m[, j, drop = FALSE]
#'     storage.mode(m) <- "double"
#'     m
#' }
#' X <- list(methylation = mk(X1, 1:10), clinical = mk(X2), cells = mk(X3))
#'
#' fit <- mgcca(X, filename = tempfile(fileext = ".h5"), nfac = 2,
#'              method = "penalized", lambda = rep(0.1, 3), scores = TRUE)
#'
#' ## B is tiny here so the example runs quickly; a real run uses the default.
#' ## "both" adds leave-one-level-out on top of the subsampling, so the two
#' ## methods appear side by side in the summary.
#' cd4 <- X$cells[, "CD4T"]
#' grp <- stats::setNames(
#'     ifelse(cd4 > stats::median(cd4), "CD4T high", "CD4T low"),
#'     rownames(X$cells))
#'
#' stab <- mgccaStability(fit, method = "both", group = grp, B = 3, seed = 1)
#' stab
#'
#' ## Read the overlap next to the rank margin: a high overlap on a low margin
#' ## compares directions barely present in the shared participants.
#' stab$summary_metrics
#' stab$resamples
#'
#' ## summary() adds the worst resamples; plot() puts the two quantities on
#' ## the same panel.
#' summary(stab)
#' plot(stab)
#' @export
mgccaStability <- function(x, method = c("subsample", "loco", "both"),
                           group = NULL, strata = NULL, B = 200L,
                           fraction = 0.632, seed = NULL,
                           lambda = NULL, gamma = 1,
                           store_name = "stability",
                           backend = c("auto", "memory", "hdf5"),
                           block_size = 0L, store = FALSE, threads = NULL,
                           balance = FALSE) {
    cl <- match.call()
    .mgcca_refuse_memory(x)          # in-memory fits have no source blocks on disk
    method <- match.arg(method); backend <- match.arg(backend)
    if (!is.logical(balance) || length(balance) != 1L || is.na(balance))
        stop("`balance` must be TRUE or FALSE", call. = FALSE)
    if (method %in% c("loco", "both") && is.null(group))
        stop("method '", method, "' leaves out one level of `group` at a time, so ",
             "`group` is required. Use method = \"subsample\" if you have no grouping.",
             call. = FALSE)
    if (!(fraction > 0 && fraction < 1))
        stop("`fraction` must lie strictly between 0 and 1", call. = FALSE)

    ctx <- .mgcca_rel_context(x)
    # ONE open for the whole analysis, release armed before the handle exists.
    # See R/mgcca_file_handle.R.
    on.exit(.mgcca_rel_release(ctx), add = TRUE)
    ctx$handle <- .mgcca_rel_hold(ctx$file)
    ids <- ctx$ids; n <- length(ids)
    G  <- if (is.null(group))  NULL else .mgcca_rel_group(group, ids)
    ST <- if (is.null(strata)) NULL else .mgcca_rel_group(strata, ids, min_size = 1L)

    chosen <- .mgcca_rel_backend(backend, ctx)
    blocks <- .mgcca_rel_block_grams(ctx, chosen, block_size, threads)
    # Named under balancing, so a block that cannot be balanced is refused by
    # name, in the reference fit and in every resample. The unbalanced path is
    # left as it was.
    if (balance) names(blocks$Glist) <- ctx$datasets
    lam <- if (is.null(lambda)) .mgcca_rel_lambda(blocks$Glist, ctx$L, gamma)
           else if (length(lambda) == 1L) rep(as.numeric(lambda), length(ctx$datasets))
           else as.numeric(lambda)

    # A refusal here is an error, as in mgccaSensitivity(): without a reference
    # there is nothing to compare the resamples with.
    ref <- reliability_reference_fit(blocks$Glist, blocks$present, lam, ctx$L,
                                     balance = balance)
    Vref <- ref$V[, seq_len(ctx$L), drop = FALSE]
    rownames(Vref) <- ids

    # The plan is drawn ONCE and archived, so the result carries what produced it
    # rather than a seed that only reproduces it under the same RNG settings.
    # The seed applies to that draw alone (.mgcca_with_seed lives in
    # mgcca_select_lambda.R) and the session's stream is restored: the draws for
    # a given seed are the ones set.seed(seed) produced; the stream survives.
    rng <- list(kind = RNGkind(), seed = seed)
    plan <- list()
    if (method %in% c("subsample", "both")) {
        k <- max(2L, floor(fraction * n))
        plan <- .mgcca_with_seed(seed, lapply(seq_len(B), function(b) {
            keep <- if (is.null(ST)) sort(sample.int(n, k)) else
                sort(unlist(lapply(split(seq_len(n), ST$code[match(seq_len(n), ST$index + 1L)]),
                                   function(idx) {
                                       idx <- idx[!is.na(idx)]
                                       if (!length(idx)) return(integer(0))
                                       sample(idx, max(1L, floor(fraction * length(idx))))
                                   })))
            list(method = "subsample", id = b, keep = keep,
                 left_out = NA_character_)
        }))
    }
    if (method %in% c("loco", "both")) {
        gi <- G$index + 1L
        for (l in seq_along(G$levels)) {
            drop_pos <- gi[G$code == (l - 1L)]
            plan[[length(plan) + 1L]] <- list(method = "loco", id = l,
                                              keep = setdiff(seq_len(n), drop_pos),
                                              left_out = G$levels[l])
        }
    }

    rows <- vector("list", length(plan))
    wrows <- vector("list", length(plan))
    for (i in seq_along(plan)) {
        pl <- plan[[i]]; keep <- pl$keep
        Gs <- lapply(blocks$Glist,  function(g) g[keep, keep, drop = FALSE])
        Ps <- lapply(blocks$present, function(p) p[keep])
        # Under balancing the ceilings and weights come from the restricted Grams
        # and availability, not from the reference. A block that cannot be
        # balanced here fails this refit only, and is reported below like any
        # other failed refit.
        fitb <- try(reliability_reference_fit(Gs, Ps, lam, ctx$L, balance = balance),
                    silent = TRUE)
        if (inherits(fitb, "try-error")) {
            rows[[i]] <- data.frame(method = pl$method, id = pl$id,
                                    left_out = pl$left_out, n = length(keep),
                                    overlap = NA_real_, rank_margin = NA_real_,
                                    ok = FALSE,
                                    reason = trimws(conditionMessage(attr(fitb, "condition"))),
                                    stringsAsFactors = FALSE)
            next
        }
        Vb <- fitb$V[, seq_len(ctx$L), drop = FALSE]
        Vr <- Vref[keep, , drop = FALSE]
        # Is the comparison well posed on the shared participants at all?
        margin <- .mgcca_rel_frame_margin(Vr)
        ov <- reliability_subspace_overlap(Vr, Vb)
        # The overlap is NA when either frame has rank below L on the shared
        # participants. That is not a result, so the resample is not a success:
        # it is counted as failed, with the reason, and its margin is kept.
        ok <- !is.na(ov)
        rows[[i]] <- data.frame(method = pl$method, id = pl$id,
                                left_out = pl$left_out, n = length(keep),
                                overlap = ov, rank_margin = margin, ok = ok,
                                reason = if (ok) NA_character_ else paste0(
                                    "the overlap is not defined: the reference frame ",
                                    "restricted to the kept participants, or the ",
                                    "refit's own frame, has rank below L = ", ctx$L,
                                    " (see rank_margin)"),
                                stringsAsFactors = FALSE)
        if (balance)
            wrows[[i]] <- data.frame(method = pl$method, id = pl$id,
                                     block = ctx$datasets, ceiling = fitb$cL,
                                     weight = fitb$w, rank = fitb$rank_num,
                                     stringsAsFactors = FALSE)
    }
    res_tab <- do.call(rbind, rows)

    smry <- do.call(rbind, lapply(split(res_tab, res_tab$method), function(d) {
        o <- d$overlap[d$ok]
        data.frame(method = d$method[1], n_resamples = nrow(d), n_failed = sum(!d$ok),
                   overlap_min = if (length(o)) min(o) else NA_real_,
                   overlap_median = if (length(o)) stats::median(o) else NA_real_,
                   rank_margin_min = if (length(o)) min(d$rank_margin[d$ok]) else NA_real_,
                   stringsAsFactors = FALSE)
    }))

    out <- list(resamples = res_tab, summary_metrics = smry,
                reference = list(mu = ref$mu, gap = ref$gap, L = ctx$L),
                validity = .mgcca_rel_validity(list(gap = ref$gap, mu = ref$mu)),
                settings = list(method = method, B = B, fraction = fraction,
                                backend = chosen, block_size = block_size,
                                lambda = lam, gamma = gamma,
                                lambda_source = if (is.null(lambda)) "guarded rule" else "user",
                                strata = if (is.null(ST)) NULL else ST$levels,
                                rng = rng, balance = balance),
                plan = plan, groups = if (is.null(G)) NULL else G$levels,
                provenance = ctx$provenance, call = cl)
    # Absent when unbalanced: there are no weights to report.
    if (balance) {
        wtab <- do.call(rbind, wrows)
        if (is.null(wtab))
            wtab <- data.frame(method = character(0), id = integer(0),
                               block = character(0), ceiling = numeric(0),
                               weight = numeric(0), rank = integer(0),
                               stringsAsFactors = FALSE)
        rownames(wtab) <- NULL
        out$balancing <- list(
            reference = data.frame(block = ctx$datasets, ceiling = ref$cL,
                                   weight = ref$w, rank = ref$rank_num,
                                   stringsAsFactors = FALSE),
            resamples = wtab)
    }
    class(out) <- "mgcca_stability"
    tables <- list(resamples = out$resamples, summary_metrics = out$summary_metrics)
    if (balance)
        tables <- c(tables, list(balancing_reference = out$balancing$reference,
                                 balancing_resamples = out$balancing$resamples))
    if (isTRUE(store))
        out$storage <- .mgcca_rel_store(out, ctx$file, store_name, tables)
    out
}

#' @details \code{print()} reports the resampling settings (and, for a
#'   balanced run, the reference block weights), then
#'   \code{summary_metrics}, then the number of failed resamples,
#'   and closes with the reminder that the rank margin says whether the
#'   comparison is well posed rather than whether the components are separated.
#'
#' @param object An object of class \code{"mgcca_stability"}, as returned by
#'   \code{mgccaStability()}.
#' @param ... Ignored.
#' @return \code{print()} returns its argument invisibly and
#'   \code{summary()} returns \code{object} invisibly, both being called for
#'   what they write to the console; \code{plot()} returns a \code{ggplot}
#'   object, which draws when printed.
#' @rdname mgccaStability
#' @export
print.mgcca_stability <- function(x, ...) {
    s <- x$settings
    cat("mgcca subspace stability\n")
    cat(sprintf("  method   : %s ; L = %d ; backend = %s\n",
                s$method, x$reference$L, s$backend))
    if (s$method %in% c("subsample", "both"))
        cat(sprintf("  subsample: B = %d, fraction = %.3f%s\n", s$B, s$fraction,
                    if (is.null(s$strata)) "" else
                        paste0(", stratified by ", length(s$strata), " levels")))
    if (!is.null(x$groups))
        cat(sprintf("  groups   : %s\n", paste(x$groups, collapse = ", ")))
    # Unbalanced results carry no `balancing` and print as they always did.
    if (!is.null(x[["balancing"]]))
        cat(sprintf("  balancing: top-L block weights, recomputed in every refit\n"),
            sprintf("             reference %s\n",
                    paste(sprintf("%s %.3g", x$balancing$reference$block,
                                  x$balancing$reference$weight), collapse = ", ")),
            sep = "")
    cat("\n"); print(format(x$summary_metrics, digits = 4), row.names = FALSE)
    nf <- sum(!x$resamples$ok)
    if (nf)
        cat(sprintf("\n  ! %d resample(s) did not produce an overlap; see $resamples$reason.\n", nf))
    cat("\n  overlap = agreement with the reference subspace on the SHARED participants.\n")
    cat("  rank_margin = ratio of the smallest to the largest singular value of the\n")
    cat("  reference frame restricted to them (its reciprocal condition number): it\n")
    cat("  says whether that comparison is well posed, NOT whether the components are\n")
    cat("  separated. A random share of an orthonormal frame's rows keeps this ratio\n")
    cat("  near 1, so a value well below 1 signals genuine ill-conditioning.\n")
    invisible(x)
}

#' @details \code{summary()} prints all of that and then the ten worst
#'   resamples, ordered by overlap, so the tail of the distribution is what is
#'   shown rather than its head.
#' @rdname mgccaStability
#' @export
summary.mgcca_stability <- function(object, ...) {
    print(object)
    cat("\nPer-resample\n")
    d <- object$resamples
    print(format(utils::head(d[order(d$overlap), ], 10), digits = 4), row.names = FALSE)
    if (nrow(d) > 10) cat("  ... ", nrow(d) - 10, " more (worst shown first)\n", sep = "")
    invisible(object)
}

#' @details \code{plot()} draws one point per successful resample, overlap
#'   against rank margin and coloured by method. Reading the two axes together
#'   is the point: a high overlap at a low rank margin compares directions
#'   barely present in the shared participants. Failed resamples carry no
#'   overlap and are absent from the panel; they stay in
#'   \code{$resamples} with their reason.
#' @rdname mgccaStability
#' @export
plot.mgcca_stability <- function(x, ...) {
    d <- x$resamples[x$resamples$ok, , drop = FALSE]
    if (!nrow(d)) stop("no resample produced a fit, so there is nothing to plot",
                       call. = FALSE)
    d$label <- ifelse(is.na(d$left_out), paste0("#", d$id), d$left_out)
    ggplot2::ggplot(d, ggplot2::aes(x = .data$rank_margin, y = .data$overlap,
                                    colour = .data$method)) +
        ggplot2::geom_point(size = 2, alpha = 0.8) +
        ggplot2::scale_colour_manual(values = .mgcca_palette, name = NULL) +
        ggplot2::labs(x = "rank margin (smallest / largest singular value)",
                      y = "subspace overlap with the reference",
                      title = "Subspace stability under resampling",
                      subtitle = "points at a low rank margin compare directions barely present in the shared set") +
        .mgcca_theme()
}

# Rank margin of a frame: the ratio of its smallest to its largest singular
# value (the reciprocal condition number). Scale-free, so an orthonormal frame
# restricted to any subset of its rows stays near one unless the restriction
# makes it genuinely ill-conditioned; the bare smallest singular value would
# instead shrink with the square root of the retained fraction.
.mgcca_rel_frame_margin <- function(V) {
    d <- svd(V, nu = 0, nv = 0)$d
    if (min(d) <= 0) 0 else min(d) / max(d)
}
