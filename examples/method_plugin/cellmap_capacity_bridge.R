# SPDX-License-Identifier: GPL-3.0-or-later
#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("usage: cellmap_capacity_bridge.R INPUT_DIR OUTPUT_DIR THREADS")
input_dir <- normalizePath(args[[1]], mustWork = TRUE)
output_dir <- normalizePath(args[[2]], mustWork = FALSE)
workers <- as.integer(args[[3]])
if (is.na(workers) || workers < 1L || workers > 8L) stop("THREADS must be between 1 and 8")
if (dir.exists(output_dir)) stop("OUTPUT_DIR must be new")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(CellMap)
  library(clue)
  library(jsonlite)
})
bridge_path <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[[1L]])
source(file.path(dirname(normalizePath(bridge_path, mustWork = TRUE)), "cellmap_seed_genes.R"))
set.seed(20261121)

read_ids <- function(name) {
  tab <- read.delim(file.path(input_dir, name), header = FALSE,
                    colClasses = "character", check.names = FALSE)
  values <- tab[[1L]]
  if (!length(values) || anyNA(values) || any(!nzchar(values)) || anyDuplicated(values)) {
    stop(paste(name, "must contain a nonempty unique ID axis"))
  }
  values
}
read_mtx <- function(name, ids, features) {
  value <- as(readMM(gzfile(file.path(input_dir, name))), "CsparseMatrix")
  if (!identical(dim(value), c(length(ids), length(features)))) stop(paste(name, "dimensions do not match axes"))
  dimnames(value) <- list(ids, features)
  Matrix::t(value)
}

spatial_ids <- read_ids("spatial_ids.tsv")
reference_ids <- read_ids("reference_ids.tsv")
features <- read_ids("features.tsv")
spatial_counts <- read_mtx("spatial.mtx.gz", spatial_ids, features)
reference_counts <- read_mtx("reference.mtx.gz", reference_ids, features)
coordinates <- read.delim(file.path(input_dir, "coordinates.tsv"), row.names = 1L,
                          check.names = FALSE, stringsAsFactors = FALSE)
if (!identical(rownames(coordinates), spatial_ids) || !identical(names(coordinates), c("x", "y")) ||
    any(!is.finite(as.matrix(coordinates)))) stop("coordinates must exactly match the spatial axis and be finite x/y values")
capacities_table <- read.delim(file.path(input_dir, "capacities.tsv"), row.names = 1L,
                               check.names = FALSE, stringsAsFactors = FALSE)
if (!identical(rownames(capacities_table), spatial_ids) || !identical(names(capacities_table), "capacity")) {
  stop("capacities must exactly match the complete spatial axis")
}
capacities <- as.numeric(capacities_table$capacity)
names(capacities) <- spatial_ids
if (any(!is.finite(capacities)) || any(capacities < 0) || any(capacities != floor(capacities)) ||
    sum(capacities) < 1 || sum(capacities) > length(reference_ids)) stop("invalid or infeasible registered capacities")

labels <- read.delim(file.path(input_dir, "cell_types.tsv"), row.names = 1L,
                     check.names = FALSE, stringsAsFactors = FALSE)
if (!identical(rownames(labels), reference_ids) || !identical(names(labels), "CellType") ||
    anyNA(labels$CellType) || any(!nzchar(labels$CellType))) stop("CellType labels must exactly cover the full reference axis")

# Construct the method's Seurat inputs from the frozen mapping matrices only.
st.obj <- CellMap::createSpObj(counts = spatial_counts, coord.df = coordinates,
                               coord.label = c("x", "y"), class = "SlideSeq")
st.obj <- NormalizeData(st.obj, assay = "Spatial", verbose = FALSE)
sc.meta <- data.frame(CellType = labels$CellType, row.names = reference_ids,
                      stringsAsFactors = FALSE)
sc.obj <- CreateSeuratObject(counts = reference_counts, assay = "RNA", meta.data = sc.meta)
sc.obj <- NormalizeData(sc.obj, assay = "RNA", verbose = FALSE)
Idents(sc.obj) <- sc.obj$CellType

# The published high-resolution workflow requires precomputed spatial clusters.
# Retain CellMap's normalization, marker, RF, transfer-anchor and cosine stages.
st.obj <- CellMap::processSpatialData(st.obj)
st.obj <- FindVariableFeatures(st.obj, verbose = FALSE)
st.obj <- ScaleData(st.obj, verbose = FALSE)
pcs <- min(30L, ncol(st.obj) - 1L, length(VariableFeatures(st.obj)) - 1L)
if (pcs < 2L) stop("too few spatial units or variable features for CellMap clustering")
st.obj <- RunPCA(st.obj, npcs = pcs, verbose = FALSE)
st.obj <- FindNeighbors(st.obj, dims = seq_len(pcs), verbose = FALSE)
st.obj <- FindClusters(st.obj, random.seed = 20261121, verbose = FALSE)

sc.obj <- CellMap::processScData(sc.obj, min.sc.cells = 50)
if (!identical(sort(Cells(sc.obj)), sort(reference_ids))) {
  stop("CellMap preprocessing filtered or reordered the frozen full reference pool")
}
avg.expr.ref <- AverageExpression(sc.obj, assay = "SCT", verbose = FALSE)$SCT
seed.genes <- cellmap_ident_seed_genes(avg.expr.ref, factor.size = 0.1, count = 10)
ref.data <- as.matrix(GetAssayData(sc.obj, assay = "SCT", layer = "data"))
ref.markers <- CellMap::searchMarkersByCorr(ref.data, seed.genes, scale.data = TRUE,
                                             p.cut = 0.1, seed.num = 10, n.workers = workers)
markers <- CellMap::buildSigMatrix(ref.markers, avg.expr.ref, min.size = 10, max.size = 200)
if (length(markers) < 30L) stop("CellMap's fixed 30-dimensional transfer embedding requires at least 30 marker features")

# Compatibility bridge for the pinned package's direct Assay@data access.
# It keeps its CCA anchor, TransferData, integrated-expression and UMAP steps.
cellmap_get_interdata <- function(sc.obj, st.obj, markers) {
  spot_ids <- Cells(st.obj)
  cell_ids <- Cells(sc.obj)
  st.obj$id <- spot_ids
  sc.obj$id <- cell_ids
  st.obj$type <- "st"
  sc.obj$type <- "sc"
  DefaultAssay(st.obj) <- "Spatial"
  DefaultAssay(sc.obj) <- "RNA"
  transfer_features <- intersect(markers, rownames(st.obj))
  anchors <- FindTransferAnchors(reference = sc.obj, query = st.obj,
                                 features = transfer_features, reduction = "cca")
  transferred <- TransferData(anchorset = anchors, refdata =
    GetAssayData(sc.obj, assay = "RNA", layer = "data")[transfer_features, , drop = FALSE],
    weight.reduction = "cca")
  transferred_data <- GetAssayData(transferred, layer = "data")[transfer_features, , drop = FALSE]
  reference_data <- GetAssayData(sc.obj, assay = "RNA", layer = "data")[transfer_features, , drop = FALSE]
  if (!identical(colnames(transferred_data), spot_ids) || !identical(colnames(reference_data), cell_ids)) {
    stop("CellMap transfer changed the frozen spot or reference order")
  }
  combined_data <- cbind(as.matrix(transferred_data), as.matrix(reference_data))
  combined_meta <- dplyr::bind_rows(st.obj@meta.data, sc.obj@meta.data)
  rownames(combined_meta) <- c(spot_ids, cell_ids)
  integrated <- CreateSeuratObject(counts = combined_data, assay = "integrate",
                                   meta.data = combined_meta)
  integrated <- SetAssayData(integrated, assay = "integrate", layer = "data",
                             new.data = combined_data)
  integrated <- ScaleData(integrated, features = rownames(combined_data), verbose = FALSE)
  integrated <- RunPCA(integrated, features = rownames(combined_data), verbose = FALSE)
  RunUMAP(integrated, dims = 1:30, verbose = FALSE)
}

sc.st.obj <- cellmap_get_interdata(sc.obj, st.obj, markers)
embedding <- Embeddings(sc.st.obj, "umap")
st_embedding <- embedding[spatial_ids, , drop = FALSE]
sc_embedding <- embedding[reference_ids, , drop = FALSE]
if (any(!is.finite(st_embedding)) || any(!is.finite(sc_embedding))) stop("CellMap UMAP embedding is nonfinite")
dist2 <- outer(rowSums(st_embedding * st_embedding), rowSums(sc_embedding * sc_embedding), `+`) -
  2 * tcrossprod(st_embedding, sc_embedding)
dist_matrix <- sqrt(pmax(dist2, 0))
dimnames(dist_matrix) <- list(spatial_ids, reference_ids)
rm(dist2)
near_cells <- CellMap::getCells(dist_matrix, k = 5)
pred <- CellMap::trainModel(st.obj, sc.obj, near_cells, markers, n.workers = workers)

# This is the source-equivalent CellMap cosine matrix with an explicit worker
# limit. The upstream helper ignores n.workers and calls detectCores().
spot_clusters <- setNames(as.character(st.obj$seurat_clusters), Cells(st.obj))
predicted_clusters <- setNames(as.character(pred$prediction$cluster), pred$prediction$cell)
genes <- intersect(rownames(st.obj), markers)
sc_data <- GetAssayData(sc.obj, assay = "SCT", layer = "data")[genes, , drop = FALSE]
st_data <- GetAssayData(st.obj, assay = "SCT", layer = "data")[genes, , drop = FALSE]
positive_capacity_spots <- spatial_ids[capacities[spatial_ids] > 0]
cluster_ids <- unique(spot_clusters[positive_capacity_spots])
similarities <- list()
for (cluster_id in cluster_ids) {
  spots <- positive_capacity_spots[spot_clusters[positive_capacity_spots] == cluster_id]
  cells <- reference_ids[predicted_clusters[reference_ids] == cluster_id]
  if (!length(cells)) stop(paste("CellMap predicted no candidate references for cluster", cluster_id))
  left <- as.matrix(st_data[genes, spots, drop = FALSE])
  right <- as.matrix(sc_data[genes, cells, drop = FALSE])
  left_norm <- sqrt(colSums(left * left))
  right_norm <- sqrt(colSums(right * right))
  if (any(left_norm == 0) || any(right_norm == 0)) stop("CellMap cosine score is undefined for zero-norm profiles")
  sim <- crossprod(left, right) / outer(left_norm, right_norm)
  if (any(!is.finite(sim))) stop("CellMap cosine scores are nonfinite")
  dimnames(sim) <- list(spots, cells)
  similarities[[cluster_id]] <- sim
  rm(left, right, sim)
}

# Apply the native linear assignment formula for both rectangular and square
# feasible matrices. Upstream's fallback uses replacement when slots >= cells.
assignments <- list()
assignment_index <- 0L
score_path <- file.path(output_dir, "scores.tsv.gz")
score_con <- gzfile(score_path, open = "wt")
edge_count <- 0
for (cluster_id in names(similarities)) {
  sim <- similarities[[cluster_id]]
  rows <- which(capacities[rownames(sim)] > 0)
  if (!length(rows)) next
  sim <- sim[rows, , drop = FALSE]
  cluster_caps <- capacities[rownames(sim)]
  slots <- sum(cluster_caps)
  if (slots > ncol(sim)) stop(paste("registered capacities exceed unique CellMap candidates in cluster", cluster_id))
  if (slots > 0) {
    slot_rows <- rep(seq_len(nrow(sim)), times = as.integer(cluster_caps))
    expanded <- sim[slot_rows, , drop = FALSE]
    solved <- clue::solve_LSAP(1 - expanded, maximum = FALSE)
    selected <- colnames(sim)[as.integer(solved)]
    if (anyDuplicated(selected) || length(selected) != slots) stop("CellMap native linear assignment violated reference uniqueness")
    assignment_index <- assignment_index + 1L
    assignments[[assignment_index]] <- data.frame(
      spot_id = rep(rownames(sim), times = as.integer(cluster_caps)),
      reference_id = selected, stringsAsFactors = FALSE)
    rm(expanded, solved, selected, slot_rows)
  }
  edge_index <- which(is.finite(sim), arr.ind = TRUE)
  edge_count <- edge_count + nrow(edge_index)
  write.table(data.frame(spot_id = rownames(sim)[edge_index[, 1L]],
                         reference_id = colnames(sim)[edge_index[, 2L]],
                         score = sim[edge_index], stringsAsFactors = FALSE),
              file = score_con, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = FALSE)
  rm(edge_index, sim)
}
close(score_con)
native_assignments <- if (length(assignments)) do.call(rbind, assignments) else data.frame()
if (nrow(native_assignments) != sum(capacities) || anyDuplicated(native_assignments$reference_id)) {
  stop("CellMap capacity-aware native assignment failed exact slot or uniqueness validation")
}
write.table(native_assignments, file.path(output_dir, "native_assignments.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write_json(list(status = "completed", method = "CellMap", tag = "v1.1.0",
                package_version = as.character(packageVersion("CellMap")),
                spatial_units = length(spatial_ids), reference_cells = length(reference_ids),
                mapping_features = length(features), capacity_sum = sum(capacities),
                supported_edges = edge_count, marker_features = as.character(markers),
                environment = list(R = R.version.string,
                                   CellMap = as.character(packageVersion("CellMap")),
                                   Seurat = as.character(packageVersion("Seurat")),
                                   dplyr = as.character(packageVersion("dplyr")),
                                   randomForest = as.character(packageVersion("randomForest")),
                                   Matrix = as.character(packageVersion("Matrix")),
                                   clue = as.character(packageVersion("clue"))),
                threads = workers, truth_input_used = FALSE),
           file.path(output_dir, "bridge_result.json"), auto_unbox = TRUE, pretty = TRUE)
