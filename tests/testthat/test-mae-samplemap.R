# A MultiAssayExperiment names the samples of each experiment with that
# experiment's own column names and says, in sampleMap(), which participant
# each sample belongs to. These tests pin down that getTables(), the importer
# behind mgcca()/mgccaImportHDF5() and mgccaAudit() all read the participants
# through the sampleMap, and agree with each other and with the list input.
# Everything is synthetic and built here.

h5_cleanup_on_exit()

sm_participants <- sprintf("P%02d", 1:12)

# Participant-indexed truth: three tables with partial overlaps.
#   rna  : P01-P09            met : P04-P12          prot: P01-P03, P06, P10-P12
# P06 is in all three, P01-P03 in rna and prot, P10-P12 in met and prot.
sm_truth <- function() {
  set.seed(42)
  P <- sm_participants
  mk <- function(ids, vars) matrix(rnorm(length(ids) * length(vars)),
                                   length(ids), length(vars),
                                   dimnames = list(ids, vars))
  list(rna  = mk(P[1:9], paste0("gene", 1:4)),
       met  = mk(P[4:12], paste0("cg", 1:3)),
       prot = mk(P[c(1:3, 6, 10:12)], paste0("prot", 1:2)))
}

# Each experiment names its samples its own way; none of them is the
# participant identifier.
sm_sample_ids <- list(
  rna  = function(p) paste0(p, "_rna"),
  met  = function(p) paste0("MET-", p, "-01A"),
  prot = function(p) sprintf("prot_s%02d", match(p, sm_participants)))

# Build the MAE from the truth. `perm` reorders the samples of each experiment;
# `shuffle_map` also shuffles the rows of the sampleMap.
sm_mae <- function(truth, perm = NULL, shuffle_map = FALSE,
                   ids = sm_sample_ids) {
  exps <- list(); rows <- list()
  for (a in names(truth)) {
    tab <- truth[[a]]
    o <- if (is.null(perm[[a]])) seq_len(nrow(tab)) else perm[[a]]
    p <- rownames(tab)[o]
    s <- ids[[a]](p)
    m <- t(tab[o, , drop = FALSE])
    colnames(m) <- s
    exps[[a]] <- m
    rows[[a]] <- data.frame(assay = a, primary = p, colname = s)
  }
  sm <- do.call(rbind, rows)
  rownames(sm) <- NULL
  if (shuffle_map) sm <- sm[sample(nrow(sm)), ]
  sm$assay <- factor(sm$assay, levels = names(truth))
  cd <- data.frame(group = rep(c("case", "control"), 6),
                   row.names = sm_participants)
  MultiAssayExperiment::MultiAssayExperiment(
    MultiAssayExperiment::ExperimentList(exps), colData = cd, sampleMap = sm)
}

# The expected availability: participants in sorted order (the tables differ in
# size), TRUE where the participant has a sample in that experiment.
sm_expected_mask <- function(truth) {
  P <- sort(Reduce(union, lapply(truth, rownames)))
  out <- vapply(truth, function(tab) P %in% rownames(tab), logical(length(P)))
  rownames(out) <- P
  out
}

# Replace the sampleMap without the validity check, to build the broken
# objects a valid constructor would refuse.
sm_break <- function(mae, f) {
  sm <- MultiAssayExperiment::sampleMap(mae)
  methods::slot(mae, "sampleMap", check = FALSE) <- f(sm)
  mae
}

sm_strip <- function(fit) { attr(fit, "desc") <- NULL; unclass(fit) }

test_that("list input and the equivalent MAE give identical tables and fits", {
  skip_if_not_installed("MultiAssayExperiment")
  truth <- sm_truth()
  mae <- sm_mae(truth)

  tabs <- getTables(mae)
  expect_s3_class(tabs, "ListMAE")
  expect_identical(unclass(tabs), truth)
  expect_identical(mgcca:::.mgcca_as_tables(mae), truth)

  args <- list(nfac = 2, method = "penalized", lambda = rep(0.1, 3),
               scores = TRUE)
  fit_list <- suppressMessages(do.call(mgcca, c(list(truth), args)))
  fit_mae  <- suppressMessages(do.call(mgcca, c(list(mae), args)))
  expect_identical(fit_mae, fit_list)

  h1 <- h5_tmp(); h2 <- h5_tmp()
  f1 <- suppressMessages(do.call(mgcca, c(list(truth, filename = h1), args)))
  f2 <- suppressMessages(do.call(mgcca, c(list(mae, filename = h2), args)))
  expect_identical(sm_strip(f2), sm_strip(f1))
})

test_that("assay-specific sample IDs are mapped to the primary participant", {
  skip_if_not_installed("MultiAssayExperiment")
  # S1_rna and S1_met are the same participant P1, and so on; the values carry
  # the participant number so the correspondence can be read off directly.
  rna <- matrix(c(1, 2, 3, 11, 12, 13), 2, 3, byrow = TRUE,
                dimnames = list(c("g1", "g2"), c("S1_rna", "S2_rna", "S3_rna")))
  met <- matrix(c(102, 103, 104), 1, 3,
                dimnames = list("cg1", c("S2_met", "S3_met", "S4_met")))
  sm <- data.frame(assay = factor(c("rna", "rna", "rna", "met", "met", "met")),
                   primary = c("P1", "P2", "P3", "P2", "P3", "P4"),
                   colname = c(colnames(rna), colnames(met)))
  mae <- MultiAssayExperiment::MultiAssayExperiment(
    MultiAssayExperiment::ExperimentList(list(rna = rna, met = met)),
    sampleMap = sm)

  tabs <- getTables(mae)
  expect_identical(rownames(tabs$rna), c("P1", "P2", "P3"))
  expect_identical(rownames(tabs$met), c("P2", "P3", "P4"))
  expect_equal(tabs$rna[, "g1"], c(P1 = 1, P2 = 2, P3 = 3))
  expect_equal(tabs$rna[, "g2"], c(P1 = 11, P2 = 12, P3 = 13))
  expect_equal(tabs$met[, "cg1"], c(P2 = 102, P3 = 103, P4 = 104))

  # the participants are shared across experiments; the column names are not
  av <- mgccaAudit(mae, L = 1)$table
  expect_identical(rownames(av), c("P1", "P2", "P3", "P4"))
  expect_identical(unname(av[, "rna"]), c(TRUE, TRUE, TRUE, FALSE))
  expect_identical(unname(av[, "met"]), c(FALSE, TRUE, TRUE, TRUE))
})

test_that("shuffled and incomplete experiments keep the correspondence", {
  skip_if_not_installed("MultiAssayExperiment")
  truth <- sm_truth()
  mae <- sm_mae(truth)
  set.seed(7)
  perm <- lapply(truth, function(tab) sample(nrow(tab)))
  mae_s <- sm_mae(truth, perm = perm, shuffle_map = TRUE)

  tabs <- getTables(mae_s)
  for (a in names(truth)) {
    # each table keeps its experiment's sample order...
    expect_identical(rownames(tabs[[a]]), rownames(truth[[a]])[perm[[a]]])
    # ...and every row still holds that participant's measurements
    expect_identical(tabs[[a]][rownames(truth[[a]]), , drop = FALSE],
                     truth[[a]])
  }

  # the masks do not depend on the order of the samples or of the sampleMap
  expect_identical(mgccaAudit(mae_s, L = 1)$table,
                   mgccaAudit(mae, L = 1)$table)

  # nor does the fit: the tables differ in size, so the union is sorted and
  # the participant rows line up one for one
  args <- list(nfac = 2, method = "penalized", lambda = rep(0.1, 3),
               scores = TRUE)
  f0 <- suppressMessages(do.call(mgcca, c(list(mae), args)))
  fs <- suppressMessages(do.call(mgcca, c(list(mae_s), args)))
  expect_identical(rownames(fs$Y), rownames(f0$Y))
  expect_true(eqs(fs$Y, f0$Y, tol = 1e-8))

  # with every experiment the same size the union follows first appearance,
  # so the order changes with the shuffle -- but each participant keeps its
  # own availability
  eq <- list(
    rna  = truth$rna[c("P01", "P02", "P03", "P06", "P07", "P08", "P09"), ],
    met  = truth$met[c("P04", "P05", "P06", "P10", "P11", "P12", "P09"), ],
    prot = truth$prot)
  set.seed(8)
  perm_eq <- lapply(eq, function(tab) sample(nrow(tab)))
  av <- mgccaAudit(sm_mae(eq, perm = perm_eq), L = 1)$table
  expect_identical(rownames(av),
                   Reduce(union, Map(function(tab, o) rownames(tab)[o],
                                     eq, perm_eq)))
  for (a in names(eq))
    expect_identical(av[, a], rownames(av) %in% rownames(eq[[a]]),
                     ignore_attr = TRUE)
})

test_that("the union index and the masks are right on three partial assays", {
  skip_if_not_installed("MultiAssayExperiment")
  truth <- sm_truth()
  mae <- sm_mae(truth, perm = lapply(truth, function(tab) rev(seq_len(nrow(tab)))))
  expected <- sm_expected_mask(truth)

  a <- mgccaAudit(mae, L = 1)
  expect_identical(a$individuals, sm_participants)
  expect_identical(a$table, expected)
  expect_identical(unname(colSums(a$table)), c(9, 9, 7))
  expect_identical(unname(rowSums(a$table)[c("P01", "P06", "P07", "P12")]),
                   c(2, 3, 2, 2))

  fit <- suppressMessages(mgcca(mae, nfac = 2, method = "penalized",
                                lambda = rep(0.1, 3)))
  expect_identical(rownames(fit$Y), sm_participants)
  expect_equal(as.numeric(fit$blocks_present), as.numeric(rowSums(expected)))

  # participant-level variables line up with the fit by name
  cd <- MultiAssayExperiment::colData(mae)
  expect_identical(cd[rownames(fit$Y), "group"],
                   rep(c("case", "control"), 6))
})

test_that("two samples of one participant in an experiment are refused", {
  skip_if_not_installed("MultiAssayExperiment")
  truth <- sm_truth()
  ids <- sm_sample_ids
  mae <- sm_mae(truth, ids = ids)
  # add a second rna sample for P02 and P05: a valid MAE with replicates
  rna <- MultiAssayExperiment::experiments(mae)$rna
  extra <- rna[, c("P02_rna", "P05_rna")] + 0.5
  colnames(extra) <- c("P02_rna_rep", "P05_rna_rep")
  rna2 <- cbind(rna, extra)
  sm <- as.data.frame(MultiAssayExperiment::sampleMap(mae))
  sm <- rbind(sm, data.frame(assay = "rna", primary = c("P02", "P05"),
                             colname = colnames(extra)))
  sm$assay <- factor(sm$assay)
  ex <- as.list(MultiAssayExperiment::experiments(mae))
  ex$rna <- rna2
  rep_mae <- MultiAssayExperiment::MultiAssayExperiment(
    MultiAssayExperiment::ExperimentList(ex),
    colData = MultiAssayExperiment::colData(mae), sampleMap = sm)
  expect_true(MultiAssayExperiment::anyReplicated(rep_mae)[["rna"]])

  msg <- "experiment 'rna' has more than one sample for participant\\(s\\) 'P02', 'P05'"
  expect_error(getTables(rep_mae), msg)
  expect_error(getTables(rep_mae), "does not average, merge or drop replicates")
  expect_error(mgccaAudit(rep_mae, L = 1), msg)
  expect_error(mgcca(rep_mae, nfac = 2, lambda = 0.1), msg)
  h5 <- h5_tmp()
  expect_error(mgccaImportHDF5(rep_mae, filename = h5, overwriteFile = TRUE),
               msg)
  # refused before anything was written
  expect_false(file.exists(h5))
})

test_that("invalid or ambiguous sampleMaps are refused by every entry point", {
  skip_if_not_installed("MultiAssayExperiment")
  mae <- sm_mae(sm_truth())

  set_col <- function(sm, col, i, v) { sm[[col]][i] <- v; sm }
  rna_row <- function(sm) which(as.character(sm$assay) == "rna")[1]
  cases <- list(
    list(sm_break(mae, function(sm) set_col(sm, "colname", rna_row(sm), "ghost")),
         "names sample\\(s\\) 'ghost' for experiment 'rna'.*no such column"),
    list(sm_break(mae, function(sm) sm[-rna_row(sm), ]),
         "'P01_rna' of experiment 'rna' have no entry in the sampleMap"),
    list(sm_break(mae, function(sm) set_col(sm, "primary", rna_row(sm), NA)),
         "'P01_rna' of experiment 'rna' map to a missing or empty participant"),
    list(sm_break(mae, function(sm) set_col(sm, "primary", rna_row(sm), "")),
         "'P01_rna' of experiment 'rna' map to a missing or empty participant"),
    list(sm_break(mae, function(sm) set_col(sm, "colname", rna_row(sm), NA)),
         "experiment 'rna' with a missing or empty sample identifier"),
    list(sm_break(mae, function(sm) rbind(sm, sm[rna_row(sm), ])),
         "lists sample\\(s\\) 'P01_rna' of experiment 'rna' more than once"),
    list(sm_break(mae, function(sm) set_col(sm, "primary", rna_row(sm), "P99")),
         "participant\\(s\\) 'P99' of experiment 'rna' are not rows of colData"),
    list(sm_break(mae, function(sm) {
           sm$assay <- factor(as.character(sm$assay),
                              levels = c(levels(sm$assay), "ghost"))
           sm$assay[rna_row(sm)] <- "ghost"
           sm
         }),
         "refers to experiment\\(s\\) 'ghost'"))

  ex <- MultiAssayExperiment::experiments(mae)
  dup <- ex
  m <- dup[["rna"]]; colnames(m)[2] <- colnames(m)[1]; dup[["rna"]] <- m
  bad_dup <- mae
  methods::slot(bad_dup, "ExperimentList", check = FALSE) <- dup
  cases[[length(cases) + 1L]] <- list(
    bad_dup, "experiment 'rna' has duplicated sample identifiers 'P01_rna'")
  nocn <- ex
  m <- nocn[["met"]]; colnames(m) <- NULL; nocn[["met"]] <- m
  bad_nocn <- mae
  methods::slot(bad_nocn, "ExperimentList", check = FALSE) <- nocn
  cases[[length(cases) + 1L]] <- list(
    bad_nocn, "experiment 'met' has no sample identifiers")

  for (cs in cases) {
    expect_error(getTables(cs[[1]]), cs[[2]])
    expect_error(mgccaAudit(cs[[1]], L = 1), cs[[2]])
    expect_error(mgcca(cs[[1]], nfac = 2, lambda = 0.1), cs[[2]])
    expect_error(mgccaImportHDF5(cs[[1]], filename = h5_tmp(),
                                 overwriteFile = TRUE), cs[[2]])
  }
})

test_that("the import and the audit see the same participants and blocks", {
  skip_if_not_installed("MultiAssayExperiment")
  truth <- sm_truth()
  set.seed(9)
  mae <- sm_mae(truth, perm = lapply(truth, function(tab) sample(nrow(tab))),
                shuffle_map = TRUE)

  h5 <- h5_tmp()
  desc <- mgccaImportHDF5(mae, filename = h5, overwriteFile = TRUE)
  a_mem <- mgccaAudit(mae, L = 1)
  a_h5  <- mgccaAudit(desc, L = 1)
  expect_identical(a_h5$table, a_mem$table)
  expect_identical(a_h5$individuals, a_mem$individuals)
  expect_identical(a_h5$status$pairs, a_mem$status$pairs)
  expect_identical(a_h5$provenance$pairs$code, a_mem$provenance$pairs$code)
  expect_identical(a_mem$table, sm_expected_mask(truth))

  # and the fit run on that file uses the same index and the same presence
  fit <- suppressMessages(mgcca(desc$filename, filename = desc$filename,
                                nfac = 2, method = "penalized",
                                lambda = rep(0.1, 3)))
  expect_identical(rownames(fit$Y), a_mem$individuals)
  expect_equal(as.numeric(fit$blocks_present),
               as.numeric(rowSums(a_mem$table)))
})

test_that("the HDF5 import maps the samples and reads one assay at a time", {
  skip_if_not_installed("MultiAssayExperiment")
  truth <- sm_truth()
  set.seed(10)
  perm <- lapply(truth, function(tab) sample(nrow(tab)))
  mae <- sm_mae(truth, perm = perm)

  # Record every assay read and every HDF5 table write during the import.
  events <- character()
  orig_assay <- SummarizedExperiment::assay
  orig_write <- BigDataStatMeth::hdf5_create_matrix
  local_mocked_bindings(
    assay = function(x, i, ...) {
      events <<- c(events, "read")
      if (missing(i)) orig_assay(x, ...) else orig_assay(x, i, ...)
    }, .package = "SummarizedExperiment")
  local_mocked_bindings(
    hdf5_create_matrix = function(...) {
      events <<- c(events, "write")
      orig_write(...)
    }, .package = "BigDataStatMeth")

  # the mapping itself reads no assay
  map <- mgcca:::.mgcca_mae_map(mae)
  expect_length(events, 0L)
  expect_identical(map$primary,
                   Map(function(tab, o) rownames(tab)[o], truth, perm))

  h5 <- h5_tmp()
  desc <- mgccaImportHDF5(mae, filename = h5, overwriteFile = TRUE)
  # each assay is read right before it is written, never all up front
  expect_identical(events, rep(c("read", "write"), 3))
  # the audit of an in-memory MAE reads no assay at all
  events <- character()
  invisible(mgccaAudit(mae, L = 1))
  expect_length(events, 0L)

  # the file holds the participant identifiers, in each assay's sample order
  rn <- mgcca:::.mgcca_av_ids_hdf5(desc$filename, desc$group, desc$datasets)
  expect_identical(rn, map$primary)

  # and fitting the file gives what the list in the same order gives
  args <- list(nfac = 2, method = "penalized", lambda = rep(0.1, 3),
               scores = TRUE)
  lst <- Map(function(tab, o) tab[o, , drop = FALSE], truth, perm)
  f_list <- suppressMessages(do.call(mgcca, c(list(lst, filename = h5_tmp()),
                                              args)))
  f_file <- suppressMessages(do.call(mgcca, c(list(desc$filename,
                                                   filename = desc$filename,
                                                   datasets = desc$datasets),
                                              args)))
  expect_identical(sm_strip(f_file), sm_strip(f_list))
})

test_that("column names that already are the participants change nothing", {
  skip_if_not_installed("MultiAssayExperiment")
  # the 1.0.0 behaviour, written out: transpose each assay, keep its names
  old_tables <- function(mae) {
    out <- list()
    for (a in seq_along(mae)) {
      m <- as.matrix(SummarizedExperiment::assays(mae)[[a]])
      out[[names(SummarizedExperiment::assays(mae)[a])]] <- t(m)
    }
    class(out) <- "ListMAE"
    out
  }
  old_ids <- function(mae) {
    ex <- MultiAssayExperiment::experiments(mae)
    ids <- lapply(seq_along(ex), function(j)
      colnames(SummarizedExperiment::assay(ex[[j]])))
    names(ids) <- names(ex)
    ids
  }

  a1 <- matrix(as.double(1:40), 8, 5,
               dimnames = list(paste0("cg", 1:8), c("s3", "s1", "s5", "s2", "s4")))
  a2 <- matrix(as.double(101:118), 3, 6,
               dimnames = list(c("age", "bmi", "sbp"),
                               c("s8", "s3", "s4", "s5", "s6", "s7")))
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = matrix(as.double(1:10), 2, 5,
                                  dimnames = list(c("x", "y"),
                                                  c("s2", "s4", "s6", "s8", "s1")))))
  mae <- MultiAssayExperiment::MultiAssayExperiment(
    MultiAssayExperiment::ExperimentList(
      list(methylation = a1, clinical = a2, other = se)))

  expect_identical(getTables(mae), old_tables(mae))
  dbl <- function(m) { m <- as.matrix(m); storage.mode(m) <- "double"; m }
  expect_identical(mgcca:::.mgcca_as_tables(mae),
                   lapply(unclass(old_tables(mae)), dbl))
  expect_identical(mgcca:::.mgcca_av_ids_memory(mae), old_ids(mae))
  expect_identical(mgccaAudit(mae, L = 1)$table,
                   mgcca:::.mgcca_av_assemble(old_ids(mae)))
})
