# mgccaStability(balance = TRUE) refits the BALANCED operator: the reference
# fit and every resample's fit weight each block's summand by its top-L weight,
# and a resample's weights come from that resample's own participants.
#
# The reference below is written from the formulas alone, in plain base R, and
# shares no code with the package: it standardises the tables itself, builds the
# participant Grams itself, and takes the ridge, the ceilings, the weights, the
# operator, its spectrum and the overlap from their definitions:
#
#   G_j      = Z_j Z_j'  (Z_j standardised over its measured rows, zero elsewhere)
#   lambda_j = gamma * mean positive eigenvalue of G_j   (full sample, held fixed)
#   R_j      = (G_j + lambda_j I)^-1,  D = diag(K_ii^-1/2)
#   A_j      = D G_j R_j D,  c_jL = sum of its L largest eigenvalues
#   w_j      = J c_jL^-1 / sum_h c_hL^-1   (balanced; all one otherwise)
#   S        = D (sum_j w_j G_j R_j) D,  V_L = its top-L eigenvectors
#
# A resample restricts the full-sample Grams and availability to the kept
# participants and recomputes everything from R_j on; the ridge and the
# standardisation stay those of the full sample.

h5_cleanup_on_exit()

STAB_TOL <- 1e-10

stab_cache <- new.env(parent = emptyenv())

# Blocks of very different widths and scales, with missing rows, so the weights
# are far from one and change when participants are removed.
stab_fixture <- function() {
    if (!is.null(stab_cache$fx)) return(stab_cache$fx)
    set.seed(20261201)
    n <- 36L; L <- 2L
    ids <- sprintf("p%02d", seq_len(n))
    p <- c(narrow = 3L, middle = 8L, wide = 20L)
    Z <- matrix(stats::rnorm(n * L), n, L)
    scale_k <- c(narrow = 1, middle = 3, wide = 0.5)
    X <- lapply(names(p), function(b) {
        M <- Z %*% matrix(stats::rnorm(L * p[[b]], sd = scale_k[[b]]), L, p[[b]]) +
            matrix(stats::rnorm(n * p[[b]]), n, p[[b]])
        dimnames(M) <- list(ids, sprintf("%s_%02d", b, seq_len(p[[b]])))
        M
    })
    names(X) <- names(p)
    keep <- list(narrow = rep(TRUE, n),
                 middle = !(ids %in% ids[c(3, 9, 10, 22, 30)]),
                 wide   = !(ids %in% ids[c(1, 2, 15, 16, 17, 33, 36)]))
    tabs <- Map(function(M, k) M[k, , drop = FALSE], X, keep)
    fit <- suppressMessages(mgcca(tabs, filename = h5_tmp(), nfac = L,
                                  method = "penalized", lambda = rep(1, 3)))
    BigDataStatMeth::hdf5_close_all()
    fx <- list(tabs = tabs, fit = fit, L = L, ids = rownames(fit$Y),
               group = stats::setNames(rep(c("u", "v", "w"), length.out = n), ids))
    stab_cache$fx <- fx
    fx
}

# Full-sample Grams, availability and ridge, from the definitions.
stab_grams <- function(tabs, ids, lambda = NULL, gamma = 1) {
    n <- length(ids)
    present <- lapply(tabs, function(M) ids %in% rownames(M))
    G <- lapply(tabs, function(M) {
        Zs <- base::scale(M, center = TRUE, scale = TRUE)
        g <- matrix(0, n, n)
        i <- match(rownames(M), ids)
        g[i, i] <- base::tcrossprod(Zs)
        g
    })
    lam <- if (is.null(lambda)) vapply(G, function(g) {
        ev <- eigen(g, symmetric = TRUE, only.values = TRUE)$values
        gamma * sum(pmax(ev, 0)) / sum(ev > 1e-8 * max(ev))
    }, numeric(1)) else rep_len(as.numeric(lambda), length(tabs))
    list(G = G, present = present, lambda = lam)
}

# One fit on the participants `keep`, balanced or not.
stab_fit <- function(gr, keep, L, balance) {
    G <- lapply(gr$G, function(g) g[keep, keep, drop = FALSE])
    present <- lapply(gr$present, function(p) p[keep])
    n <- length(keep); J <- length(G)
    d <- 1 / sqrt(Reduce(`+`, lapply(present, as.numeric)))
    Mj <- lapply(seq_len(J), function(j) G[[j]] %*% solve(G[[j]] + gr$lambda[j] * diag(n)))
    cL <- vapply(seq_len(J), function(j) {
        A <- outer(d, d) * Mj[[j]]; A <- (A + t(A)) / 2
        sum(eigen(A, symmetric = TRUE, only.values = TRUE)$values[seq_len(L)])
    }, numeric(1))
    w <- if (balance) J * (1 / cL) / sum(1 / cL) else rep(1, J)
    S <- outer(d, d) * Reduce(`+`, Map(`*`, w, Mj)); S <- (S + t(S)) / 2
    e <- eigen(S, symmetric = TRUE)
    list(V = e$vectors[, seq_len(L), drop = FALSE], mu = e$values, w = w, cL = cL)
}

# Mean squared cosine of the principal angles, and the frame's condition ratio.
stab_overlap <- function(A, B)
    mean(base::svd(base::crossprod(qr.Q(qr(A)), qr.Q(qr(B))))$d^2)
stab_margin <- function(V) { d <- base::svd(V)$d; min(d) / max(d) }

# Every successful resample of `s` against the reference built here.
stab_check_resamples <- function(s, gr, L, balance, label) {
    ref <- stab_fit(gr, seq_along(gr$present[[1]]), L, balance)
    for (i in seq_along(s$plan)) {
        if (!s$resamples$ok[i]) next
        keep <- s$plan[[i]]$keep
        rb <- stab_fit(gr, keep, L, balance)
        Vr <- ref$V[keep, , drop = FALSE]
        expect_lte(abs(s$resamples$overlap[i] - stab_overlap(Vr, rb$V)), STAB_TOL,
                   label = sprintf("%s resample %d overlap", label, i))
        expect_lte(abs(s$resamples$rank_margin[i] - stab_margin(Vr)), STAB_TOL,
                   label = sprintf("%s resample %d rank margin", label, i))
        if (balance) {
            b <- s$balancing$resamples
            b <- b[b$method == s$plan[[i]]$method & b$id == s$plan[[i]]$id, ]
            expect_identical(b$block, names(gr$G))
            expect_lte(max(abs(b$weight - rb$w)), STAB_TOL,
                       label = sprintf("%s resample %d weights", label, i))
            expect_lte(max(abs(b$ceiling - rb$cL) / rb$cL), STAB_TOL,
                       label = sprintf("%s resample %d ceilings", label, i))
        }
    }
    ref
}

test_that("by default the operator is unbalanced, as before", {
    fx <- stab_fixture()
    on.exit(BigDataStatMeth::hdf5_close_all(), add = TRUE)
    expect_identical(formals(mgccaStability)$balance, FALSE)
    s <- suppressMessages(mgccaStability(fx$fit, method = "both", group = fx$group,
                                         B = 6L, seed = 1L, backend = "memory"))
    expect_null(s$balancing)
    expect_false(s$settings$balance)
    expect_true(all(s$resamples$ok))
    gr <- stab_grams(fx$tabs, fx$ids)
    ref <- stab_check_resamples(s, gr, fx$L, balance = FALSE, "unbalanced")
    expect_lte(max(abs(s$reference$mu - ref$mu)) / max(ref$mu), STAB_TOL)
    # the same run through the package's own unbalanced reference fit
    G <- lapply(gr$G, function(g) { dimnames(g) <- NULL; g })
    k <- mgcca:::reliability_reference_fit(G, gr$present, s$settings$lambda, fx$L)
    expect_lte(max(abs(s$reference$mu - k$mu)) / max(k$mu), STAB_TOL)
    expect_false(isTRUE(k$balanced))
    expect_output(print(s), "subspace stability")
    expect_false(any(grepl("balancing", capture.output(print(s)))))
})

test_that("the balanced reference operator is the one assembled from its definition", {
    fx <- stab_fixture()
    on.exit(BigDataStatMeth::hdf5_close_all(), add = TRUE)
    s <- suppressMessages(mgccaStability(fx$fit, B = 4L, seed = 2L, backend = "memory",
                                         balance = TRUE))
    gr <- stab_grams(fx$tabs, fx$ids)
    n <- length(fx$ids)
    ref <- stab_fit(gr, seq_len(n), fx$L, balance = TRUE)
    unb <- stab_fit(gr, seq_len(n), fx$L, balance = FALSE)
    # balancing matters on this fixture, so agreement below proves something
    expect_gt(max(ref$w) / min(ref$w), 1.2)
    expect_gt(1 - stab_overlap(ref$V, unb$V), 1e-6)
    b <- s$balancing$reference
    expect_identical(b$block, names(fx$tabs))
    expect_lte(max(abs(b$weight - ref$w)), STAB_TOL)
    expect_lte(max(abs(b$ceiling - ref$cL) / ref$cL), STAB_TOL)
    expect_lte(abs(mean(b$weight) - 1), STAB_TOL)
    expect_true(all(b$rank >= fx$L))
    # the whole spectrum of the operator, not only its top
    expect_lte(max(abs(s$reference$mu - ref$mu)) / max(ref$mu), STAB_TOL)
    expect_lte(abs(s$reference$gap - (ref$mu[fx$L] - ref$mu[fx$L + 1L])), STAB_TOL)
    expect_true(s$settings$balance)
    expect_output(print(s), "balancing: top-L block weights")
})

test_that("each resample's weights are recomputed from its own participants", {
    fx <- stab_fixture()
    on.exit(BigDataStatMeth::hdf5_close_all(), add = TRUE)
    s <- suppressMessages(mgccaStability(fx$fit, method = "both", group = fx$group,
                                         B = 6L, fraction = 0.6, seed = 3L,
                                         backend = "memory", balance = TRUE))
    expect_true(all(s$resamples$ok))
    gr <- stab_grams(fx$tabs, fx$ids)
    # weights, ceilings, the resample subspace and its overlap with the balanced
    # reference, all from the definitions
    stab_check_resamples(s, gr, fx$L, balance = TRUE, "balanced")
    b <- s$balancing$resamples
    expect_equal(nrow(b), length(s$plan) * length(fx$tabs))
    expect_named(b, c("method", "id", "block", "ceiling", "weight", "rank"))
    # they are not the reference weights carried over
    w_ref <- s$balancing$reference$weight[match(b$block, s$balancing$reference$block)]
    expect_gt(max(abs(b$weight - w_ref)), 1e-3)
    expect_lte(max(abs(tapply(b$weight, paste(b$method, b$id), mean) - 1)), STAB_TOL)
    # the ridge is the full sample's, and the resample checks above used it in
    # every refit: it is held fixed, as without balancing
    expect_lte(max(abs(s$settings$lambda - gr$lambda) / gr$lambda), STAB_TOL)
})

# A third block measured in only four participants. Leaving out three of them
# keeps one, so in that resample the block's Gram has rank one, below L = 2.
guard_fixture <- function() {
    if (!is.null(stab_cache$gx)) return(stab_cache$gx)
    set.seed(41)
    n <- 30L; L <- 2L
    ids <- sprintf("g%02d", seq_len(n))
    Z <- matrix(stats::rnorm(n * L), n, L)
    mk <- function(p, rows, tag) {
        M <- Z %*% matrix(stats::rnorm(L * p), L, p) + matrix(stats::rnorm(n * p), n, p)
        dimnames(M) <- list(ids, sprintf("%s%d", tag, seq_len(p)))
        M[rows, , drop = FALSE]
    }
    tabs <- list(a = mk(6L, seq_len(n), "a"), b = mk(5L, seq_len(n), "b"),
                 small = mk(3L, 1:4, "s"))
    fit <- suppressMessages(mgcca(tabs, filename = h5_tmp(), nfac = L,
                                  method = "penalized", lambda = rep(1, 3)))
    BigDataStatMeth::hdf5_close_all()
    grp <- stats::setNames(c(rep("first3", 3), rep("mid", 14), rep("last", 13)), ids)
    gx <- list(tabs = tabs, fit = fit, L = L, ids = rownames(fit$Y), group = grp)
    stab_cache$gx <- gx
    gx
}

test_that("a resample whose block cannot be balanced is reported, and the run goes on", {
    gx <- guard_fixture()
    on.exit(BigDataStatMeth::hdf5_close_all(), add = TRUE)
    s <- suppressMessages(mgccaStability(gx$fit, method = "loco", group = gx$group,
                                         backend = "memory", balance = TRUE))
    bad <- s$resamples$left_out == "first3"
    expect_false(s$resamples$ok[bad])
    expect_true(is.na(s$resamples$overlap[bad]))
    expect_match(s$resamples$reason[bad],
                 "block 'small' cannot be balanced: its summand has numerical rank 1, below L = 2",
                 fixed = TRUE)
    # the other resamples were fitted, balanced, and carry their weights
    expect_true(all(s$resamples$ok[!bad]))
    expect_equal(s$summary_metrics$n_failed, 1L)
    w <- s$balancing$resamples
    expect_false(any(w$id == s$resamples$id[bad]))
    expect_setequal(unique(w$id), s$resamples$id[!bad])
    expect_output(print(s), "did not produce an overlap")
    # Without balancing the same resample fits: the unbalanced operator has no
    # rank condition on a block's summand, only the ridge, which keeps every
    # resolvent defined.
    u <- suppressMessages(mgccaStability(gx$fit, method = "loco", group = gx$group,
                                         backend = "memory"))
    expect_true(all(u$resamples$ok))
})

test_that("a reference block that cannot be balanced stops the call by name", {
    set.seed(7)
    n <- 30L; ids <- sprintf("q%02d", seq_len(n))
    tabs <- list(one = matrix(stats::rnorm(n), n, 1, dimnames = list(ids, "v1")),
                 two = matrix(stats::rnorm(n * 6), n, 6,
                              dimnames = list(ids, sprintf("w%d", 1:6))))
    fit <- suppressMessages(mgcca(tabs, filename = h5_tmp(), nfac = 2L,
                                  method = "penalized", lambda = c(1, 1)))
    BigDataStatMeth::hdf5_close_all()
    expect_error(suppressMessages(mgccaStability(fit, B = 2L, seed = 1L,
                                                 lambda = c(1, 1), backend = "memory",
                                                 balance = TRUE)),
                 "block 'one' cannot be balanced")
    # the refusal gives the held file back
    expect_null(mgcca:::.mgcca_held_file$path)
    # unbalanced, the same reference is fitted
    s <- suppressMessages(mgccaStability(fit, B = 2L, seed = 1L, lambda = c(1, 1),
                                         backend = "memory"))
    expect_s3_class(s, "mgcca_stability")
    BigDataStatMeth::hdf5_close_all()
    expect_error(mgccaStability(fit, balance = NA), "TRUE or FALSE")
})

# Two groups of participants that share no block entries: group A is measured in
# s1 and s2 (columns 1-2) and nowhere else, group B in s1 and s2 (columns 3-4)
# and in a and b. Every column sums to exactly zero over its rows, so
# standardising leaves the zeros in place and the operator is exactly block
# diagonal, so each reference component lies wholly in A or wholly in B. Here
# there is one in each, and leaving A out zeroes a column of the restricted
# reference frame (rank margin 0), while every block still has rank L in B, so
# the refit itself succeeds, balanced or not.
split_fixture <- function() {
    if (!is.null(stab_cache$sx)) return(stab_cache$sx)
    set.seed(5)
    kA <- 8L; kB <- 24L; n <- kA + kB; L <- 2L
    ids <- sprintf("r%02d", seq_len(n)); A <- seq_len(kA); B <- kA + seq_len(kB)
    pairs <- function(m, p) {
        h <- matrix(stats::rnorm(m / 2 * p), m / 2, p)
        M <- matrix(0, m, p)
        M[seq(1, m, 2), ] <- h; M[seq(2, m, 2), ] <- -h
        M
    }
    Fa <- pairs(kA, 2)
    mk_s <- function(tag) {
        M <- matrix(0, n, 4, dimnames = list(ids, paste0(tag, 1:4)))
        M[A, 1:2] <- 3 * Fa %*% matrix(stats::rnorm(4), 2, 2) + 0.1 * pairs(kA, 2)
        M[B, 3:4] <- pairs(kB, 2)
        M
    }
    tabs <- list(s1 = mk_s("c"), s2 = mk_s("d"),
                 a = matrix(stats::rnorm(kB * 5), kB, 5,
                            dimnames = list(ids[B], paste0("a", 1:5))),
                 b = matrix(stats::rnorm(kB * 4), kB, 4,
                            dimnames = list(ids[B], paste0("b", 1:4))))
    fit <- suppressMessages(mgcca(tabs, filename = h5_tmp(), nfac = L,
                                  method = "penalized", lambda = rep(1, 4)))
    BigDataStatMeth::hdf5_close_all()
    sx <- list(tabs = tabs, fit = fit, L = L,
               group = stats::setNames(ifelse(seq_len(n) <= kA, "A", "B"), ids))
    stab_cache$sx <- sx
    sx
}

test_that("an overlap that is not defined is a failed resample, not a result", {
    sx <- split_fixture()
    on.exit(BigDataStatMeth::hdf5_close_all(), add = TRUE)
    for (bal in c(FALSE, TRUE)) {
        s <- suppressMessages(mgccaStability(sx$fit, method = "loco", group = sx$group,
                                             backend = "memory", balance = bal))
        r <- s$resamples[s$resamples$left_out == "A", ]
        lab <- if (bal) "balanced" else "unbalanced"
        expect_true(is.na(r$overlap), label = paste(lab, "overlap"))
        expect_false(r$ok, label = paste(lab, "ok"))
        expect_equal(r$rank_margin, 0, label = paste(lab, "rank margin"))
        expect_match(r$reason, "the overlap is not defined", fixed = TRUE)
        expect_match(r$reason, "rank below L = 2", fixed = TRUE)
        expect_true(all(s$summary_metrics$n_failed >= 1L))
        expect_output(print(s), "did not produce an overlap")
        # the refit itself produced a fit, so its weights are kept
        if (bal) expect_true(any(s$balancing$resamples$id == r$id))
    }
})

test_that("the memory and HDF5 routes agree on the balanced path", {
    fx <- stab_fixture()
    on.exit(BigDataStatMeth::hdf5_close_all(), add = TRUE)
    run <- function(...) suppressMessages(
        mgccaStability(fx$fit, method = "both", group = fx$group, B = 5L,
                       seed = 4L, balance = TRUE, ...))
    m <- run(backend = "memory")
    h <- run(backend = "hdf5")
    k <- run(backend = "hdf5", block_size = 3L)
    for (o in list(h, k)) {
        expect_identical(o$plan, m$plan)
        expect_identical(o$resamples$ok, m$resamples$ok)
        expect_lte(max(abs(o$resamples$overlap - m$resamples$overlap)), STAB_TOL)
        expect_lte(max(abs(o$resamples$rank_margin - m$resamples$rank_margin)), STAB_TOL)
        expect_lte(max(abs(o$reference$mu - m$reference$mu)), STAB_TOL)
        expect_lte(max(abs(o$balancing$reference$weight - m$balancing$reference$weight)),
                   STAB_TOL)
        expect_identical(o$balancing$resamples[c("method", "id", "block", "rank")],
                         m$balancing$resamples[c("method", "id", "block", "rank")])
        expect_lte(max(abs(o$balancing$resamples$weight - m$balancing$resamples$weight)),
                   STAB_TOL)
    }
    expect_identical(c(m$settings$backend, h$settings$backend), c("memory", "hdf5"))
})

test_that("a stored balanced run keeps its weights beside the resamples", {
    fx <- stab_fixture()
    on.exit(BigDataStatMeth::hdf5_close_all(), add = TRUE)
    s <- suppressMessages(mgccaStability(fx$fit, B = 3L, seed = 5L, backend = "memory",
                                         balance = TRUE, store = TRUE,
                                         store_name = "stability_balanced"))
    expect_identical(s$storage$group, "RELIABILITY/stability_balanced")
    expect_identical(s$storage$tables, c("resamples", "summary_metrics",
                                         "balancing_reference", "balancing_resamples"))
})
