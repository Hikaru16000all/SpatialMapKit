args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 5) stop("expected binary query CSV, raw reference CSV, normalized reference CSV, score file and metadata file")

query <- as.matrix(read.csv(args[[1]], row.names=1, check.names=FALSE))
reference.raw <- as.matrix(read.csv(args[[2]], row.names=1, check.names=FALSE))
reference <- as.matrix(read.csv(args[[3]], row.names=1, check.names=FALSE))
storage.mode(query) <- "double"
storage.mode(reference.raw) <- "double"
storage.mode(reference) <- "double"
if (nrow(query) < 1 || nrow(reference) < 1 || ncol(query) < 3 ||
    ncol(query) != ncol(reference) || !identical(dim(reference.raw), dim(reference))) {
  stop("mapping matrices have invalid dimensions")
}
if (!identical(colnames(query), colnames(reference)) || !identical(colnames(reference.raw), colnames(reference)) ||
    !identical(rownames(reference.raw), rownames(reference)) || any(!is.finite(query)) ||
    any(!is.finite(reference.raw)) || any(!is.finite(reference)) ||
    any(query < 0 | query > 1) || any(reference.raw < 0) || any(reference < 0) ||
    any(query != 0 & query != 1)) stop("mapping axes or values are invalid")
if (!requireNamespace("DistMap", quietly=TRUE)) stop("pinned DistMap package is not installed in R_LIBS_USER")

object <- DistMap::DistMap(raw.data=t(reference.raw), data=t(reference), insitu.matrix=query)
object <- DistMap::binarizeSingleCellData(object, quantiles=seq(0.15, 0.16, 0.01))
object <- DistMap::mapCells(object)
scores <- object@mcc.scores
if (!identical(dim(scores), c(nrow(query), nrow(reference))) ||
    !identical(rownames(scores), rownames(query))) {
  stop("native score matrix does not match the complete frozen query/reference dimensions")
}
if (is.null(colnames(scores))) colnames(scores) <- rownames(reference)
if (!identical(colnames(scores), rownames(reference)) || any(!is.finite(scores)) || any(scores <= 0)) {
  stop("native score matrix is not finite, positive and aligned to the complete frozen axes")
}
con <- file(args[[4]], open="wb")
writeBin(as.double(scores), con, size=8, endian="little")
close(con)
writeLines(c(as.character(getRversion()), as.character(utils::packageVersion("DistMap"))), args[[5]])
