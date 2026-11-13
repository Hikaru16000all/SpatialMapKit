#!/usr/bin/env Rscript
# Export the four eSpatial Slide-tags RDS inputs without filtering or normalization.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript export_slidetags_rds.R INPUT_DIRECTORY NEW_OUTPUT_DIRECTORY")
input <- normalizePath(args[1], mustWork = TRUE)
output <- args[2]
if (file.exists(output)) stop("Output directory must not already exist")
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(SeuratObject))
rna <- readRDS(file.path(input, "exp.mat.rds"))
atac <- readRDS(file.path(input, "cre.mat.rds"))
coordinates <- readRDS(file.path(input, "cells.coordinates.rds"))
metadata <- readRDS(file.path(input, "meta.data.rds"))
if (!inherits(rna, "dgCMatrix") || !inherits(atac, "dgCMatrix") || !inherits(coordinates, "DimReduc"))
    stop("Unexpected source object class")
xy <- slot(coordinates, "cell.embeddings")
ids <- colnames(rna)
valid_ids <- function(x) !is.null(x) && length(x) > 0 && !anyNA(x) &&
    !anyDuplicated(x) && all(nzchar(x)) && !any(grepl("[\t\r\n]", x))
if (!valid_ids(ids) || !valid_ids(rownames(rna)) || !valid_ids(rownames(atac)) ||
    !identical(ids, colnames(atac)) || !identical(ids, rownames(xy)) || !identical(ids, rownames(metadata)))
    stop("Cell axes must be identical and all cell and feature IDs must be unique")
if (ncol(xy) != 2 || any(!is.finite(xy)) || any(!is.finite(rna@x)) || any(!is.finite(atac@x)) ||
    any(rna@x < 0) || any(atac@x < 0) || any(rna@x != floor(rna@x)) || any(atac@x != floor(atac@x)))
    stop("Expected finite 2D coordinates and nonnegative integer-valued sparse measurements")
if (!dir.create(output, recursive = TRUE)) stop("Could not create output directory")
writeMM(rna, file.path(output, "rna.mtx"))
writeMM(atac, file.path(output, "atac.mtx"))
writeLines(ids, file.path(output, "cell_ids.txt"), useBytes = TRUE)
writeLines(rownames(rna), file.path(output, "rna_feature_ids.txt"), useBytes = TRUE)
writeLines(rownames(atac), file.path(output, "atac_feature_ids.txt"), useBytes = TRUE)
write.table(data.frame(cell_id = ids, x = xy[, 1], y = xy[, 2]), file.path(output, "coordinates.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(data.frame(cell_id = ids, metadata, check.names = FALSE), file.path(output, "metadata.tsv"),
            sep = "\t", row.names = FALSE, quote = TRUE)
for (name in c("rna", "atac")) {
    original <- get(name)
    exported <- readMM(file.path(output, paste0(name, ".mtx")))
    delta <- original - exported
    if (!identical(dim(original), dim(exported)) || length(delta@x) && any(delta@x != 0))
        stop(paste(name, "export differs from source"))
}
writeLines(c(capture.output(sessionInfo()), "", paste("cells", length(ids)),
             paste("RNA features", nrow(rna)), paste("ATAC features", nrow(atac)),
             "Matrix values compared to source after export; count provenance and coordinate units unverified."),
           file.path(output, "export_report.txt"), useBytes = TRUE)
cat("Export complete:", length(ids), "cells;", nrow(rna), "RNA features;", nrow(atac), "ATAC features\n")
