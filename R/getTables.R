#' Splits a MultiAssayExperiment in a list of tables
#'
#' @description Turns the assays of a \code{MultiAssayExperiment} into the list
#'   of tables \code{\link{mgcca}} expects. Assays are stored with features in
#'   rows and samples in columns, so each one is transposed on the way out:
#'   the tables returned have participants in rows and variables in columns.
#'
#' @details
#' \strong{Samples are matched to participants through \code{sampleMap()}.}
#' Each experiment of a \code{MultiAssayExperiment} names its samples with its
#' own column names, and the \code{sampleMap} records which participant (the
#' \code{primary} identifier, a row of \code{colData}) each sample belongs to.
#' The row names of every returned table are those primary identifiers, so
#' tables from experiments that name the same participant differently (a TCGA
#' aliquot barcode per assay, for instance) line up on the participant. Column
#' names are never assumed to be shared across experiments. When the column
#' names already are the primary identifiers, the tables are exactly the
#' transposed assays.
#'
#' Each table keeps its experiment's own sample order and holds only the
#' participants measured in that experiment: nothing is padded or dropped.
#' \code{\link{mgcca}} then aligns the tables on the union of their row names,
#' in order of first appearance when every table holds the same number of
#' participants and in sorted order otherwise, and a participant missing from a
#' table is treated as absent from it. \code{\link{mgccaAudit}} reports that
#' same index and the presence of each participant in each table.
#'
#' \strong{One sample per participant in each experiment.} If two or more
#' samples of the same experiment map to one participant (technical replicates,
#' or a tumour and a normal sample of the same patient), the call stops with an
#' error naming the experiment and the participants concerned. Replicates are
#' never averaged, merged or dropped silently; choose one sample per
#' participant first, by subsetting the object or with
#' \code{MultiAssayExperiment::mergeReplicates()}. A \code{sampleMap} that
#' cannot be read unambiguously is refused with an error as well: a sample
#' with no \code{sampleMap} entry or with more than one, an entry naming a
#' column the experiment does not have, a missing or empty identifier, or a
#' participant that is not a row of \code{colData}. Every experiment of the
#' object is checked.
#'
#' Because the row names are participant identifiers, participant-level
#' variables line up with the tables, and with a fit, by name:
#' \code{colData(mae)[rownames(fit$Y), ]} returns them in the row order of the
#' shared components.
#'
#' @param multiassayexperiment MultiAssayExperiment
#' @return A list of matrices, one per assay, named after the assays and each
#'   transposed to participants-by-variables, with the primary participant
#'   identifiers as row names. The list carries class \code{"ListMAE"}, which
#'   \code{\link{matrixChr2Num}} requires.
#' @seealso \code{\link{matrixChr2Num}}, \code{\link{mgcca}},
#'   \code{\link{mgccaAudit}}
#' @examples
#' if (requireNamespace("MultiAssayExperiment", quietly = TRUE)) {
#'   data(cardiovascular)
#'   sel <- rownames(X2)[1:20]
#'   a1 <- t(as.matrix(X1[rownames(X1) %in% sel, 1:8, drop = FALSE]))
#'   a2 <- t(as.matrix(X2[rownames(X2) %in% sel, , drop = FALSE]))
#'   mae <- MultiAssayExperiment::MultiAssayExperiment(
#'       MultiAssayExperiment::ExperimentList(
#'           list(methylation = a1, clinical = a2)))
#'
#'   tabs <- getTables(mae)
#'   names(tabs)
#'   vapply(tabs, dim, integer(2))    # individuals x variables
#'
#'   ## Experiments that name their samples differently: the sampleMap says
#'   ## which participant each sample belongs to.
#'   set.seed(1)
#'   rna <- matrix(rnorm(12), 3, 4,
#'                 dimnames = list(paste0("g", 1:3),
#'                                 c("P2_rna", "P1_rna", "P3_rna", "P4_rna")))
#'   met <- matrix(rnorm(6), 2, 3,
#'                 dimnames = list(paste0("cg", 1:2),
#'                                 c("P1_met", "P4_met", "P5_met")))
#'   smap <- data.frame(
#'       assay   = factor(c(rep("rna", 4), rep("met", 3))),
#'       primary = c("P2", "P1", "P3", "P4", "P1", "P4", "P5"),
#'       colname = c(colnames(rna), colnames(met)))
#'   mae2 <- MultiAssayExperiment::MultiAssayExperiment(
#'       MultiAssayExperiment::ExperimentList(list(rna = rna, met = met)),
#'       sampleMap = smap)
#'   lapply(getTables(mae2), rownames)
#' }
#' @export
getTables <- function(multiassayexperiment){

  # Check that the input is a MultiAssayExperiment
  if (!inherits(multiassayexperiment, "MultiAssayExperiment"))
    stop("Input must be a 'MultiAssayExperiment' object \n")

  # sample -> participant identifiers, checked before any assay is read
  map <- .mgcca_mae_map(multiassayexperiment)
  ex <- MultiAssayExperiment::experiments(multiassayexperiment)

  tables.list <- list()

  for (j in seq_along(ex)) {
    matrix.add <- t(as.matrix(SummarizedExperiment::assay(ex[[j]])))
    tables.list[[map$names[j]]] <- .mgcca_set_primary(matrix.add,
                                                      map$primary[[j]])
  }

  class(tables.list) <- "ListMAE"
  tables.list

}
