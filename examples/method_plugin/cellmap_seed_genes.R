# SPDX-License-Identifier: GPL-3.0-or-later

# Preserve CellMap::identSeedGenes while keeping the remaining-group average
# two-dimensional when only one other identity group is present.
cellmap_ident_seed_genes <- function(avg.expr, factor.size = 0.1, count = 10) {
  if (is.null(dim(avg.expr)) || length(dim(avg.expr)) != 2L || ncol(avg.expr) < 2L) {
    stop("CellMap seed selection requires at least two reference identity groups")
  }
  genes.weight <- apply(avg.expr, 1L, median)
  genes.weight <- tanh(factor.size * genes.weight / median(genes.weight))
  lapply(seq_len(ncol(avg.expr)), function(idx) {
    other.mean <- rowMeans(avg.expr[, -idx, drop = FALSE])
    xx <- (avg.expr[, idx] / other.mean * genes.weight)
    xx <- xx[!is.na(xx)]
    xx[order(xx, decreasing = TRUE)][seq_len(count)]
  }) |>
    setNames(colnames(avg.expr))
}
