# mgcca(balance = TRUE), mgccaStability(balance = TRUE) and mgccaSensitivity()
# build the same balanced operator when they are given the same configuration:
# the same standardised tables, the same penalties, the same availability
# pattern, the same balancing rule and the same retained dimension L. Then the
# three report the same block weights, and the fit, the stability reference
# fit and the sensitivity operator retain the same top-L projector.
#
# The configuration has to be made to coincide; it does not by default.
#   - mgccaStability() and mgccaSensitivity() always standardise the tables and,
#     without `lambda`, compute their own ridge from `gamma`. The fit's ridge is
#     therefore passed to both explicitly (attr(fit, "desc")$lambda), and the
#     fit standardises (scale = TRUE, its default). A fit with scale = FALSE,
#     or a call that leaves `lambda` unset, is not covered here.
#   - mgccaSensitivity() sets a non-finite query entry to zero. The query does
#     not enter the operator, so a finite query is used and nothing depends on it.
# Only this matching case is pinned. Participants are compared by ID.

h5_cleanup_on_exit()

ACROSS_TOL <- 1e-10                     # weights, ceilings, eigenvalues
ACROSS_PROJ_TOL <- 1e-9                 # projectors

across_tables <- function(n = 36L, L = 2L, seed = 20261201) {
    set.seed(seed)
    ids <- sample(sprintf("id%03d", seq_len(n)))      # unsorted on purpose
    p <- c(narrow = 3L, middle = 8L, wide = 50L)
    sc <- c(narrow = 1, middle = 3, wide = 0.5)
    Z <- matrix(stats::rnorm(n * L), n, L)
    X <- lapply(names(p), function(b) {
        M <- Z %*% matrix(stats::rnorm(L * p[[b]], sd = sc[[b]]), L, p[[b]]) +
            matrix(stats::rnorm(n * p[[b]]), n, p[[b]])
        dimnames(M) <- list(ids, sprintf("%s_%02d", b, seq_len(p[[b]])))
        M
    })
    names(X) <- names(p)
    X$middle <- X$middle[-c(3, 9, 10, 22, 30), , drop = FALSE]
    X$wide   <- X$wide[-c(1, 2, 15, 16, 17, 33, 36), , drop = FALSE]
    X
}

# Top-L projector of the whitened operator, from a fit's Y: V = sqrt(K / J) Y.
across_fit_projector <- function(fit) {
    J <- length(attr(fit, "desc")$datasets)
    V <- sqrt(as.numeric(fit$blocks_present) / J) * fit$Y
    P <- tcrossprod(V)
    dimnames(P) <- list(rownames(fit$Y), rownames(fit$Y))
    P
}

across_rel <- function(a, b) {
    a <- as.numeric(a); b <- as.numeric(b)
    max(abs(a - b) / pmax(abs(a), abs(b), 1e-300))
}

across_same_weights <- function(a, b) {
    expect_identical(as.character(a$block), as.character(b$block))
    expect_identical(as.integer(a$rank), as.integer(b$rank))
    expect_lte(across_rel(a$ceiling, b$ceiling), ACROSS_TOL)
    expect_lte(across_rel(a$weight, b$weight), ACROSS_TOL)
}

# The fit's ridge: unequal explicit values, and the one mgcca() computes itself.
across_cases <- list(explicit = c(50, 5, 0.2), computed = NULL)

for (cs in names(across_cases)) for (backend in c("memory", "hdf5")) {
    test_that(sprintf("fit, stability and sensitivity balance alike (%s lambda, %s)",
                      cs, backend), {
        tabs <- across_tables()
        L <- 2L
        fit <- suppressMessages(mgcca(tabs, filename = h5_tmp(), nfac = L,
                                      method = "penalized",
                                      lambda = across_cases[[cs]],
                                      scale = TRUE, scores = TRUE, balance = TRUE))
        BigDataStatMeth::hdf5_close_all()
        desc <- attr(fit, "desc")
        lam <- as.numeric(desc$lambda)
        expect_length(lam, length(tabs))
        ids <- rownames(fit$Y)

        # The stability result reports the reference spectrum and weights but
        # not its frame, so the frame is recorded from the reference fit the
        # function makes (its first call of the reference fit).
        ref_fit <- reliability_reference_fit
        seen <- new.env(parent = emptyenv())
        local_mocked_bindings(reliability_reference_fit = function(...) {
            r <- ref_fit(...)
            if (is.null(seen$ref)) seen$ref <- r
            r
        })
        stab <- mgccaStability(fit, method = "subsample", B = 2L, seed = 1L,
                               lambda = lam, balance = TRUE, backend = backend)
        BigDataStatMeth::hdf5_close_all()
        expect_false(is.null(seen$ref))

        query <- stats::setNames(rev(seq_along(ids)) / 10, ids)
        sens <- mgccaSensitivity(fit, query = query, lambda = lam,
                                 backend = backend)
        BigDataStatMeth::hdf5_close_all()

        # the same ridge reached both layers
        expect_identical(stab$settings$lambda, lam)
        expect_identical(sens$settings$lambda, lam)
        expect_identical(sens$settings$L, L)

        # the three weight tables
        wfit <- desc$balancing
        expect_identical(names(wfit), c("block", "ceiling", "weight", "rank"))
        expect_identical(names(sens$balancing), names(wfit))
        expect_identical(names(stab$balancing$reference), names(wfit))
        expect_gt(max(wfit$weight) / min(wfit$weight), 1.3)  # balancing matters
        across_same_weights(wfit, sens$balancing)
        across_same_weights(wfit, stab$balancing$reference)

        # the same spectrum
        expect_lte(across_rel(stab$reference$mu[seq_len(L)], desc$eig_values),
                   ACROSS_TOL)
        expect_lte(abs(stab$reference$gap - fit$eigen$gap) / stab$reference$mu[1],
                   1e-8)

        # the same retained projector, rows aligned by participant ID
        Pfit <- across_fit_projector(fit)

        Ys <- sens$reference$Y                    # D V_L, rows named by ID
        K <- as.numeric(fit$blocks_present)[match(rownames(Ys), ids)]
        Vs <- sqrt(K) * Ys
        Psens <- tcrossprod(Vs)
        dimnames(Psens) <- list(rownames(Ys), rownames(Ys))
        expect_setequal(rownames(Psens), ids)
        expect_lte(max(abs(Pfit - Psens[ids, ids])), ACROSS_PROJ_TOL)

        Vst <- seen$ref$V[, seq_len(L), drop = FALSE]
        rownames(Vst) <- ids                      # the stability layer's order
        Pstab <- tcrossprod(Vst)
        expect_lte(max(abs(Pfit - Pstab[ids, ids])), ACROSS_PROJ_TOL)
        expect_lte(max(abs(Psens[ids, ids] - Pstab[ids, ids])), ACROSS_PROJ_TOL)
    })
}
