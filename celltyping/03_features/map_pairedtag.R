#!/usr/bin/env Rscript
# Per-cell Paired-Tag H3K27ac class scores. For each class, the fraction of the cell's 5-kb bin counts in
# that class's signature bins, transformed as log(1 + 1e4 x), centred within each cell and standardised
# within each class (score_<class>). Cluster labels are not used.
suppressMessages({
  library(Seurat)
  library(Signac)
  library(Matrix)
  library(GenomicRanges)
  library(IRanges)
})
set.seed(42)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) stop("usage: map_pairedtag.R SAMPLE OBJECT SIGNATURE_DIR OUT.csv")
sid <- args[1]; object_path <- args[2]; sigdir <- args[3]; outfile <- args[4]
classes <- c("Excitatory", "Inhibitory", "Oligo_OPC", "Astro_Epen", "Vascular", "Immune")

cat("loading", object_path, "\n")
obj <- readRDS(object_path)
DefaultAssay(obj) <- "ATAC"
counts <- tryCatch(GetAssayData(obj, assay = "ATAC", layer = "counts"),
                   error = function(e) GetAssayData(obj, assay = "ATAC", slot = "counts"))
gr <- granges(obj[["ATAC"]])
if (length(gr) != nrow(counts)) stop("ATAC ranges and count rows differ")
ncount <- Matrix::colSums(counts)
if (any(ncount <= 0)) stop("zero-depth cells present")

read_bed <- function(path) {
  x <- read.delim(path, header = FALSE, col.names = c("chr", "start", "end"))
  GRanges(x$chr, IRanges(x$start + 1L, x$end))
}
raw <- matrix(0, nrow = ncol(counts), ncol = length(classes),
              dimnames = list(colnames(counts), classes))
nhit <- integer(length(classes)); names(nhit) <- classes
for (cl in classes) {
  sig <- read_bed(file.path(sigdir, paste0(cl, ".bed")))
  ix <- unique(queryHits(findOverlaps(gr, sig, ignore.strand = TRUE)))
  nhit[cl] <- length(ix)
  if (!length(ix)) stop("no overlapping bins for ", cl)
  raw[, cl] <- Matrix::colSums(counts[ix, , drop = FALSE]) / ncount
  cat(cl, "signature bins", length(sig), "query overlaps", length(ix), "\n")
}

# Same cross-class/cross-cell calibration used by the locked enrichment workflow.
calibrate <- function(m) {
  z <- log1p(1e4 * m)
  z <- z - rowMeans(z)
  z <- sweep(z, 2, colMeans(z), "-")
  z <- sweep(z, 2, apply(z, 2, sd) + 1e-9, "/")
  z
}
zcell <- calibrate(raw)
direct <- classes[max.col(zcell, ties.method = "first")]

softmax_conf <- function(z) {
  e <- exp(z - apply(z, 1, max))
  e <- e / rowSums(e)
  apply(e, 1, max)
}
md <- obj[[]]
coord <- function(candidates) {
  hit <- candidates[candidates %in% colnames(md)]
  if (length(hit)) as.numeric(md[[hit[1]]]) else rep(NA_real_, nrow(md))
}
out <- data.frame(cell = colnames(obj),
                  px = coord(c("pxl_col_in_fullres", "px", "x")),
                  py = coord(c("pxl_row_in_fullres", "py", "y")),
                  nCount = ncount,
                  pairedtag_direct = direct,
                  confidence_direct = softmax_conf(zcell),
                  stringsAsFactors = FALSE)
for (cl in classes) out[[paste0("score_", cl)]] <- zcell[, cl]
write.csv(out, outfile, row.names = FALSE)
cat("sample", sid, "cells", nrow(out), "median depth", median(ncount), "\n")
for (m in c("pairedtag_direct")) {
  cat(m, paste(names(table(out[[m]])), as.integer(table(out[[m]])), collapse = "; "), "\n")
}
cat("wrote", outfile, "\n")
