# mgcca(balance = TRUE): the tables are weighted by their top-L weights before
# the shared components are taken.
#
#   A_j  = D M_j D,  D = K^{-1/2}       (M_j = G_j (G_j + lambda_j I)^{-1})
#   c_jL = sum of the L largest eigenvalues of A_j
#   w_j  = J c_jL^{-1} / sum_h c_hL^{-1}            (weights average one)
#   S    = sum_j w_j A_j,  Y = sqrt(J) D V_L(S)     (K and D unchanged)
#
# The reference below is written from these formulas in plain base R and shares
# no code with the package. The fixtures are built so that balancing matters
# (weights far from one), have missing rows, mix narrow (p < n) and wide
# (p > n) tables, and use participant IDs whose sorted order differs from their
# order of appearance, so every comparison has to align by ID.

h5_cleanup_on_exit()

BAL_TOL <- 1e-10                        # weights, ceilings, eigenvalues, gap

# ---- fixtures ----------------------------------------------------------------
bal_tables <- function(p = c(narrow = 3L, middle = 8L, wide = 50L),
                       missing = TRUE, n = 36L, L = 2L, seed = 20261201) {
    set.seed(seed)
    ids <- sample(sprintf("id%03d", seq_len(n)))      # unsorted on purpose
    Z <- matrix(stats::rnorm(n * L), n, L)
    sc <- stats::setNames(rep_len(c(1, 3, 0.5, 2), length(p)), names(p))
    X <- lapply(names(p), function(b) {
        M <- Z %*% matrix(stats::rnorm(L * p[[b]], sd = sc[[b]]), L, p[[b]]) +
            matrix(stats::rnorm(n * p[[b]]), n, p[[b]])
        dimnames(M) <- list(ids, sprintf("%s_%02d", b, seq_len(p[[b]])))
        M
    })
    names(X) <- names(p)
    if (missing) {
        drop <- list(c(3, 9, 10, 22, 30), c(1, 2, 15, 16, 17, 33, 36), c(5, 6))
        for (j in seq_along(X)[-1])
            X[[j]] <- X[[j]][-drop[[(j - 2L) %% 3L + 1L]], , drop = FALSE]
    }
    X
}

# Unequal explicit penalties spread the capacities: the weights then range over
# a factor of about 1.4 to 3 across the fixtures below.
bal_lambda <- function(tabs) rep_len(c(50, 5, 0.2), length(tabs))

# ---- the reference, from the definitions ---------------------------------------
bal_reference <- function(tabs, ids, L, lambda, balance = TRUE) {
    n <- length(ids); J <- length(tabs)
    present <- lapply(tabs, function(M) ids %in% rownames(M))
    G <- lapply(tabs, function(M) {
        Zs <- base::scale(M, center = TRUE, scale = TRUE)
        g <- matrix(0, n, n)
        i <- match(rownames(M), ids)
        g[i, i] <- base::tcrossprod(Zs)
        g
    })
    K <- Reduce(`+`, lapply(present, as.numeric))
    d <- 1 / sqrt(K)
    A <- lapply(seq_len(J), function(j) {
        Mj <- G[[j]] %*% solve(G[[j]] + lambda[j] * diag(n))
        a <- outer(d, d) * Mj
        (a + t(a)) / 2
    })
    ev <- lapply(A, function(a) eigen(a, symmetric = TRUE, only.values = TRUE)$values)
    cL <- vapply(ev, function(e) sum(e[seq_len(L)]), numeric(1))
    rk <- vapply(ev, function(e) sum(e > 1e-8 * e[1L]), integer(1))
    w <- if (balance) J * (1 / cL) / sum(1 / cL) else rep(1, J)
    S <- Reduce(`+`, Map(`*`, w, A))
    e <- eigen(S, symmetric = TRUE)
    V <- e$vectors[, seq_len(L), drop = FALSE]
    Y <- sqrt(J) * (d * V)
    dimnames(Y) <- list(ids, paste0("comp", seq_len(L)))
    list(w = w, cL = cL, rank = rk, mu = e$values, gap = e$values[L] - e$values[L + 1L],
         P = tcrossprod(V), Y = Y, K = K, G = G, present = present)
}

# ---- comparison helpers ----------------------------------------------------------
bal_rel <- function(a, b) {
    a <- as.numeric(a); b <- as.numeric(b)
    ok <- is.finite(a) & is.finite(b)
    if (!any(ok)) return(0)
    den <- pmax(abs(a[ok]), abs(b[ok])); den[den < 1e-300] <- 1
    max(abs(a[ok] - b[ok]) / den)
}
bal_rel_sign <- function(A, B) {
    A <- as.matrix(A); B <- as.matrix(B)
    max(vapply(seq_len(ncol(A)), function(k)
        min(bal_rel(A[, k], B[, k]), bal_rel(A[, k], -B[, k])), numeric(1)))
}
# The fitted top-L projector of the whitened operator, recovered from Y alone:
# V_L = sqrt(K / J) Y, with K the number of tables each individual is in.
bal_projector <- function(fit) {
    J <- length(attr(fit, "desc")$datasets)
    V <- sqrt(fit$blocks_present / J) * fit$Y
    tcrossprod(unname(V))
}
bal_fit <- function(tabs, filename = NULL, L = 2L, lambda = bal_lambda(tabs),
                    balance = TRUE, scores = TRUE, ...) {
    suppressMessages(mgcca(tabs, filename = filename, nfac = L,
                           method = "penalized", lambda = lambda,
                           scores = scores, balance = balance, ...))
}

# ---- 1. the default is unchanged ---------------------------------------------------
test_that("balance = FALSE is the default and gives the same fit as omitting it", {
    expect_identical(eval(formals(mgcca)$balance), FALSE)
    tabs <- bal_tables()
    a <- suppressMessages(mgcca(tabs, nfac = 2, method = "penalized",
                                lambda = bal_lambda(tabs), scores = TRUE))
    b <- bal_fit(tabs, balance = FALSE)
    expect_identical(a, b)
    expect_null(attr(a, "desc")$balance)
    expect_null(attr(a, "desc")$balancing)

    h1 <- h5_tmp(); h2 <- h5_tmp()
    c1 <- suppressMessages(mgcca(tabs, filename = h1, nfac = 2,
                                 method = "penalized", lambda = bal_lambda(tabs),
                                 scores = TRUE))
    c2 <- bal_fit(tabs, filename = h2, balance = FALSE)
    BigDataStatMeth::hdf5_close_all()
    d1 <- attr(c1, "desc"); d2 <- attr(c2, "desc")
    attr(c1, "desc") <- attr(c2, "desc") <- NULL
    expect_identical(c1, c2)
    d1$filename <- d2$filename <- NULL
    expect_identical(d1, d2)
})

# ---- 2. formula oracle (both routes) ------------------------------------------------
for (backend in c("memory", "file")) {
    test_that(sprintf("balanced operator == sum_j w_j A_j from the definitions (%s)",
                      backend), {
        tabs <- bal_tables()
        fit <- bal_fit(tabs, filename = if (backend == "file") h5_tmp())
        BigDataStatMeth::hdf5_close_all()
        ids <- rownames(fit$Y)
        ref <- bal_reference(tabs, ids, 2L, bal_lambda(tabs))
        bal <- attr(fit, "desc")$balancing

        # the fixture is one where balancing matters
        expect_gt(max(ref$w) / min(ref$w), 1.5)

        expect_true(isTRUE(attr(fit, "desc")$balance))
        expect_identical(bal$block, names(tabs))
        expect_lte(bal_rel(bal$weight, ref$w), BAL_TOL)
        expect_lte(bal_rel(bal$ceiling, ref$cL), BAL_TOL)
        expect_identical(bal$rank, ref$rank)
        expect_equal(mean(bal$weight), 1, tolerance = 1e-14)
        expect_lte(bal_rel(fit$AVE$AVE_inner_model, ref$mu[1:2]), BAL_TOL)
        expect_lte(bal_rel(attr(fit, "desc")$eig_values, ref$mu[1:2]), BAL_TOL)
        expect_lte(bal_rel(fit$eigen$gap, ref$gap), 1e-8)
        expect_lte(max(abs(bal_projector(fit) - ref$P)), 1e-9)
        expect_lte(bal_rel_sign(fit$Y, ref$Y[ids, ]), 1e-8)

        # and it is not the unbalanced fit
        ref0 <- bal_reference(tabs, ids, 2L, bal_lambda(tabs), balance = FALSE)
        expect_gt(max(abs(bal_projector(fit) - ref0$P)), 1e-3)
    })
}

# ---- 3. research equivalence --------------------------------------------------------
# The reliability layer's balanced operator (reliability_reference_fit with
# balance = TRUE) carries the semantics of the research topL_weights/rebalance
# code: same weights, same guards, same tolerances. A balanced fit must give the
# same weights, eigenvalues, gap and top-L projector on the same Grams and the
# same explicit lambda, aligned by participant ID. Its V is compared, never a Y.
bal_cases <- list(
    mixed_incomplete  = list(p = c(narrow = 3L, middle = 8L, wide = 50L), missing = TRUE),
    wide_complete     = list(p = c(a = 40L, b = 60L, c = 45L), missing = FALSE),
    narrow_incomplete = list(p = c(a = 3L, b = 5L, c = 9L, d = 4L), missing = TRUE))

for (cs in names(bal_cases)) for (backend in c("memory", "file")) {
    test_that(sprintf("balanced fit == reliability reference fit: %s (%s)", cs, backend), {
        tabs <- bal_tables(p = bal_cases[[cs]]$p, missing = bal_cases[[cs]]$missing)
        lam <- bal_lambda(tabs)
        fit <- bal_fit(tabs, filename = if (backend == "file") h5_tmp(), lambda = lam)
        BigDataStatMeth::hdf5_close_all()
        ids <- rownames(fit$Y)
        ref <- bal_reference(tabs, ids, 2L, lam)
        rf <- reliability_reference_fit(ref$G, ref$present, lam, 2L, balance = TRUE)
        bal <- attr(fit, "desc")$balancing
        expect_lte(bal_rel(bal$weight, rf$w), BAL_TOL)
        expect_lte(bal_rel(bal$ceiling, rf$cL), BAL_TOL)
        expect_identical(as.integer(bal$rank), as.integer(rf$rank_num))
        expect_lte(bal_rel(fit$AVE$AVE_inner_model, rf$mu[1:2]), BAL_TOL)
        expect_lte(bal_rel(fit$eigen$gap, rf$gap), 1e-8)
        VL <- rf$V[, 1:2]
        expect_lte(max(abs(bal_projector(fit) - tcrossprod(VL))), 1e-9)
    })
}

# The research code itself (fit_pgcca + topL_weights + rebalance), when its
# sources are available to the developer. Not part of the shipped checks.
test_that("balanced fit == research topL_weights/rebalance (developer check)", {
    dir <- Sys.getenv("MGCCA_RESEARCH_DIR", "")
    skip_if(!nzchar(dir), "MGCCA_RESEARCH_DIR not set")
    est <- file.path(dir, "calibration", "estimator.R")
    ins <- file.path(dir, "helix", "institution_balancing.R")
    skip_if(!file.exists(est) || !file.exists(ins), "research sources not found")
    env <- new.env()
    sys.source(est, envir = env); sys.source(ins, envir = env)
    for (cs in names(bal_cases)) for (backend in c("memory", "file")) {
        tabs <- bal_tables(p = bal_cases[[cs]]$p, missing = bal_cases[[cs]]$missing)
        lam <- bal_lambda(tabs)
        fit <- bal_fit(tabs, filename = if (backend == "file") h5_tmp(), lambda = lam)
        BigDataStatMeth::hdf5_close_all()
        rf <- env$fit_pgcca(tabs, lambda = lam, L = 2L)
        tw <- env$topL_weights(rf)
        rb <- env$rebalance(rf, tw$w)
        o <- match(rownames(fit$Y), rf$ids)              # align by ID
        expect_false(anyNA(o))
        bal <- attr(fit, "desc")$balancing
        expect_lte(bal_rel(bal$weight, tw$w), BAL_TOL)
        expect_lte(bal_rel(bal$ceiling, tw$cL), BAL_TOL)
        expect_identical(as.integer(bal$rank), as.integer(tw$rank_num))
        expect_lte(bal_rel(fit$AVE$AVE_inner_model, rb$mu[1:2]), BAL_TOL)
        expect_lte(bal_rel(fit$eigen$gap, rb$gap), 1e-8)
        expect_lte(max(abs(bal_projector(fit) - rb$P[o, o])), 1e-9)
    }
})

# ---- 4. the availability normalisation is kept --------------------------------------
for (backend in c("memory", "file")) {
    test_that(sprintf("a balanced fit keeps Y'KY = J I (%s)", backend), {
        tabs <- bal_tables()
        fit <- bal_fit(tabs, filename = if (backend == "file") h5_tmp())
        BigDataStatMeth::hdf5_close_all()
        K <- as.numeric(fit$blocks_present)
        YKY <- crossprod(fit$Y, K * fit$Y)
        expect_lte(max(abs(YKY - length(tabs) * diag(2))), 1e-10)
    })
}

# ---- 5. in-memory and file-backed agree --------------------------------------------
bal_routes <- c("auto", "cov", "dual")
for (rt in bal_routes) {
    test_that(sprintf("balanced fit: RAM <-> HDF5 agree (route = %s)", rt), {
        tabs <- bal_tables()
        mem  <- bal_fit(tabs, route = rt)
        disk <- bal_fit(tabs, filename = h5_tmp(), route = rt)
        BigDataStatMeth::hdf5_close_all()
        bm <- attr(mem, "desc")$balancing; bd <- attr(disk, "desc")$balancing
        expect_identical(bm$block, bd$block)
        expect_identical(bm$rank, bd$rank)
        expect_lte(bal_rel(bm$weight, bd$weight), BAL_TOL)
        expect_lte(bal_rel(bm$ceiling, bd$ceiling), BAL_TOL)
        expect_lte(bal_rel(mem$AVE$AVE_inner_model, disk$AVE$AVE_inner_model), BAL_TOL)
        expect_lte(bal_rel(mem$eigen$gap, disk$eigen$gap), 1e-8)
        expect_identical(rownames(mem$Y), rownames(disk$Y))
        expect_lte(bal_rel_sign(mem$Y, disk$Y), 1e-8)
        for (ds in names(tabs)) {
            expect_lte(bal_rel_sign(mem$corsY[[ds]], disk$corsY[[ds]]), 1e-8)
            expect_lte(bal_rel(mem$pval.cor[[ds]], disk$pval.cor[[ds]]), 1e-5)
            expect_lte(bal_rel_sign(mem$scores[[ds]], disk$scores[[ds]]), 1e-5)
            expect_lte(bal_rel_sign(mem$weights[[ds]], disk$weights[[ds]]), 1e-5)
        }
    })
}

# This fixture is ill-conditioned (see test-memory.R): the HDF5 route's
# block-Cholesky inverse is the looser one, and Y agrees to about 2e-8 there.
test_that("balanced fit: RAM <-> HDF5 agree on the shipped omics fixture", {
    if (!file.exists(fixture_path("mgcca_subset.rds"))) skip("fixture not shipped")
    tabs <- readRDS(fixture_path("mgcca_subset.rds"))
    lam <- rep(0.1, length(tabs))
    mem  <- bal_fit(tabs, lambda = lam)
    disk <- bal_fit(tabs, filename = h5_tmp(), lambda = lam)
    BigDataStatMeth::hdf5_close_all()
    expect_lte(bal_rel(attr(mem, "desc")$balancing$weight,
                       attr(disk, "desc")$balancing$weight), BAL_TOL)
    expect_lte(bal_rel(mem$AVE$AVE_inner_model, disk$AVE$AVE_inner_model), BAL_TOL)
    expect_lte(bal_rel_sign(mem$Y, disk$Y), 1e-7)
    for (ds in names(tabs))
        expect_lte(bal_rel_sign(mem$scores[[ds]], disk$scores[[ds]]), 1e-5)
})

# ---- 6. predict and reload -----------------------------------------------------------
test_that("predict() projects new individuals with the balanced weights", {
    tabs <- bal_tables(n = 48L)
    ids <- rownames(tabs[[1]])
    new <- ids[1:8]
    train <- lapply(tabs, function(M) M[!rownames(M) %in% new, , drop = FALSE])
    newd  <- lapply(tabs, function(M) M[rownames(M) %in% new, , drop = FALSE])
    for (backend in c("memory", "file")) {
        fit <- bal_fit(train, filename = if (backend == "file") h5_tmp())
        BigDataStatMeth::hdf5_close_all()
        pr <- predict(fit, newdata = newd)
        expect_identical(names(pr), names(tabs))
        # the projection rule reproduces the fit's own scores on training rows
        tr <- predict(fit, newdata = train)
        for (ds in names(tabs)) {
            expect_identical(nrow(pr[[ds]]), nrow(newd[[ds]]))
            expect_true(all(is.finite(pr[[ds]])))
            r <- rownames(train[[ds]])
            expect_lte(max(abs(tr[[ds]] - fit$scores[[ds]][r, ])), 1e-8)
        }
        # and it is not the unbalanced projection
        fit0 <- bal_fit(train, balance = FALSE)
        pr0 <- predict(fit0, newdata = newd)
        expect_gt(max(vapply(names(tabs), function(ds)
            bal_rel_sign(pr[[ds]], pr0[[ds]]), numeric(1))), 1e-3)
    }
})

test_that("mgccaLoad() restores a balanced fit from its file", {
    tabs <- bal_tables()
    h5 <- h5_tmp()
    fit <- bal_fit(tabs, filename = h5)
    BigDataStatMeth::hdf5_close_all()
    re <- mgccaLoad(h5)
    BigDataStatMeth::hdf5_close_all()
    expect_true(isTRUE(attr(re, "desc")$balance))
    expect_identical(attr(re, "desc")$balancing, attr(fit, "desc")$balancing)
    expect_identical(re$Y, fit$Y)
    expect_identical(re$scores, fit$scores)
    expect_identical(re$weights, fit$weights)
    newd <- lapply(tabs, function(M) M[1:5, , drop = FALSE])
    expect_identical(predict(re, newdata = newd), predict(fit, newdata = newd))
    expect_output(print(re), "balanced    : yes")

    # an unbalanced file reloads without any balancing
    h0 <- h5_tmp()
    bal_fit(tabs, filename = h0, balance = FALSE, collect = FALSE)
    BigDataStatMeth::hdf5_close_all()
    r0 <- mgccaLoad(h0)
    BigDataStatMeth::hdf5_close_all()
    expect_null(attr(r0, "desc")$balance)
    expect_null(attr(r0, "desc")$balancing)
})

# ---- 7. refusals -----------------------------------------------------------------------
test_that("balance = TRUE is refused for any method but penalized", {
    tabs <- bal_tables(p = c(a = 3L, b = 5L, c = 9L))
    for (mt in c("solve", "geninv", "ginv")) {
        expect_error(mgcca(tabs, nfac = 2, method = mt, balance = TRUE),
                     paste0("method \"", mt, "\" was given"))
        h5 <- h5_tmp()
        expect_error(mgcca(tabs, filename = h5, nfac = 2, method = mt, balance = TRUE),
                     "defined for method = \"penalized\" only")
        expect_false(file.exists(h5))                  # refused before the import
    }
    expect_error(mgcca(tabs, balance = NA), "'balance' must be TRUE or FALSE")
    expect_error(mgcca(tabs, balance = "yes"), "'balance' must be TRUE or FALSE")
})

test_that("a table with rank below L is refused, naming it, on both routes", {
    tabs <- bal_tables(p = c(single = 1L, middle = 8L, wide = 50L))
    for (backend in c("memory", "file")) {
        err <- tryCatch(bal_fit(tabs, filename = if (backend == "file") h5_tmp()),
                        error = identity)
        BigDataStatMeth::hdf5_close_all()
        expect_s3_class(err, "mgcca_balance_ineligible")
        expect_match(conditionMessage(err), "block 'single' cannot be balanced")
        expect_match(conditionMessage(err), "numerical rank 1, below L = 2")
        expect_match(conditionMessage(err), "balance = FALSE")
        expect_false(grepl("mgcca_rcpp", conditionMessage(err)))
    }
    # the same tables fit unbalanced without complaint
    expect_s3_class(bal_fit(tabs, balance = FALSE), "mgcca")
})

test_that("a table with a zero capacity is refused, never capped", {
    tabs <- bal_tables()
    lam <- c(1, 2, 1e14)     # wide table shrunk to a capacity below 1e-8
    for (backend in c("memory", "file")) {
        err <- tryCatch(bal_fit(tabs, filename = if (backend == "file") h5_tmp(),
                                lambda = lam), error = identity)
        BigDataStatMeth::hdf5_close_all()
        expect_s3_class(err, "mgcca_balance_ineligible")
        expect_match(conditionMessage(err), "block 'wide' cannot be balanced: the sum")
    }
})

test_that("balancing beyond the direct eigensolver's budget is refused", {
    tabs <- bal_tables()
    for (env in list(c(MGCCA_EIGEN_DIRECT_MAX = "10"),
                     c(MGCCA_EIGEN_MAX_MB = "0.001"))) {
        err <- withr::with_envvar(env,
            tryCatch(bal_fit(tabs, filename = h5_tmp()), error = identity))
        BigDataStatMeth::hdf5_close_all()
        expect_s3_class(err, "mgcca_balance_too_large")
        expect_match(conditionMessage(err), "balance = TRUE is not available")
        expect_match(conditionMessage(err), "n = 36 individuals")
        expect_match(conditionMessage(err), "Fit with balance = FALSE")
    }
})
