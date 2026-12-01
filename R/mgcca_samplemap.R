## Participant identifiers of a MultiAssayExperiment, read through its sampleMap.
##
## A MultiAssayExperiment names the samples of each experiment with that
## experiment's own column names (a TCGA aliquot barcode, say) and records, in
## sampleMap(), which participant ("primary") each sample belongs to. mgcca
## aligns tables on participants, so every MAE entry point -- getTables(), the
## import used by mgcca() and mgccaImportHDF5(), and mgccaAudit() -- turns the
## column names of each experiment into primary identifiers with this one
## helper, and builds the participant index and the availability masks from
## what it returns.
##
## Only column names and the sampleMap are read: no assay value is touched, so
## the importer can still materialise one experiment at a time afterwards.
##
## Rules, checked for every experiment of the object:
##   * each column of the experiment has exactly one sampleMap entry, and each
##     sampleMap entry names a column of its experiment;
##   * sample and participant identifiers are neither NA nor empty, and every
##     participant is a row of colData();
##   * at most one sample per participant within an experiment. Replicates are
##     refused, never averaged, merged or dropped.
##
## Returns list(names, sample, primary): the experiment names, and for each
## experiment its column names and the matching primary identifiers, both in
## the experiment's own column order. When the column names already are the
## primaries the two vectors are identical and the tables come out exactly as
## they did before the sampleMap was read.
.mgcca_mae_map <- function(x) {
    if (!requireNamespace("MultiAssayExperiment", quietly = TRUE))
        stop("package 'MultiAssayExperiment' is required for this input",
             call. = FALSE)
    ex  <- MultiAssayExperiment::experiments(x)
    nms <- names(ex)
    sm  <- MultiAssayExperiment::sampleMap(x)
    sm_assay   <- as.character(sm$assay)
    sm_primary <- as.character(sm$primary)
    sm_colname <- as.character(sm$colname)
    participants <- rownames(MultiAssayExperiment::colData(x))

    unknown <- setdiff(unique(sm_assay), nms)
    if (length(unknown))
        stop("the sampleMap refers to experiment(s) ", .mgcca_quote(unknown),
             " that the MultiAssayExperiment does not hold.", call. = FALSE)

    sample  <- vector("list", length(ex))
    primary <- vector("list", length(ex))
    names(sample) <- names(primary) <- nms
    for (j in seq_along(ex)) {
        nm <- nms[j]
        cn <- colnames(ex[[j]])
        if (!length(cn))
            stop("experiment '", nm, "' has no sample identifiers (column ",
                 "names), so its samples cannot be matched to participants.",
                 call. = FALSE)
        if (anyNA(cn) || any(!nzchar(cn)))
            stop("experiment '", nm, "' has missing or empty sample ",
                 "identifiers (column names).", call. = FALSE)
        if (anyDuplicated(cn))
            stop("experiment '", nm, "' has duplicated sample identifiers ",
                 .mgcca_quote(unique(cn[duplicated(cn)])), ", so its samples ",
                 "cannot be matched to the sampleMap unambiguously.",
                 call. = FALSE)

        rows <- which(sm_assay == nm)
        smc  <- sm_colname[rows]
        smp  <- sm_primary[rows]
        if (anyNA(smc) || any(!nzchar(smc)))
            stop("the sampleMap has entries for experiment '", nm, "' with a ",
                 "missing or empty sample identifier (colname).", call. = FALSE)
        if (anyDuplicated(smc))
            stop("the sampleMap lists sample(s) ",
                 .mgcca_quote(unique(smc[duplicated(smc)])), " of experiment '",
                 nm, "' more than once, so their participant is ambiguous.",
                 call. = FALSE)
        extra <- setdiff(smc, cn)
        if (length(extra))
            stop("the sampleMap names sample(s) ", .mgcca_quote(extra),
                 " for experiment '", nm, "', but that experiment has no such ",
                 "column(s).", call. = FALSE)
        unmapped <- setdiff(cn, smc)
        if (length(unmapped))
            stop("sample(s) ", .mgcca_quote(unmapped), " of experiment '", nm,
                 "' have no entry in the sampleMap, so their participant is ",
                 "unknown.", call. = FALSE)

        p <- smp[match(cn, smc)]
        bad <- is.na(p) | !nzchar(p)
        if (any(bad))
            stop("sample(s) ", .mgcca_quote(cn[bad]), " of experiment '", nm,
                 "' map to a missing or empty participant identifier ",
                 "(primary) in the sampleMap.", call. = FALSE)
        orphan <- setdiff(p, participants)
        if (length(orphan))
            stop("participant(s) ", .mgcca_quote(orphan), " of experiment '",
                 nm, "' are not rows of colData().", call. = FALSE)
        if (anyDuplicated(p)) {
            rep_p <- unique(p[duplicated(p)])
            stop("experiment '", nm, "' has more than one sample for ",
                 "participant(s) ", .mgcca_quote(rep_p), " (samples ",
                 .mgcca_quote(cn[p %in% rep_p]), "). mgcca takes at most one ",
                 "sample per participant in each experiment and does not ",
                 "average, merge or drop replicates: choose one sample per ",
                 "participant first, for example by subsetting the ",
                 "MultiAssayExperiment or with ",
                 "MultiAssayExperiment::mergeReplicates().", call. = FALSE)
        }
        sample[[j]]  <- cn
        primary[[j]] <- p
    }
    list(names = nms, sample = sample, primary = primary)
}

## Label the rows of a transposed assay (individuals x variables) with the
## participant identifiers. Left untouched when they already are those
## identifiers, so an object whose column names are the primaries gives the
## same table, attribute for attribute, as before.
.mgcca_set_primary <- function(m, primary) {
    if (!identical(rownames(m), primary)) rownames(m) <- primary
    m
}

## Quote identifiers for an error message, the first few and a count of the
## rest, so a message about thousands of barcodes stays readable.
.mgcca_quote <- function(v, show = 5L) {
    v <- unique(as.character(v))
    out <- paste0("'", utils::head(v, show), "'", collapse = ", ")
    if (length(v) > show)
        out <- paste0(out, " and ", length(v) - show, " more")
    out
}
