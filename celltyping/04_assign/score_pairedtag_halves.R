#!/usr/bin/env Rscript
suppressMessages({
  library(Seurat)
  library(Signac)
  library(Matrix)
  library(GenomicRanges)
  library(IRanges)
})
set.seed(42)

args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 4) stop("usage: score_pairedtag_halves.R SID OBJECT SIGNATURE_DIR OUT.csv")
sid <- args[1]; object_path <- args[2]; sigdir <- args[3]; outfile <- args[4]
classes <- c("Excitatory", "Inhibitory", "Oligo_OPC", "Astro_Epen", "Vascular", "Immune")

obj <- readRDS(object_path)
DefaultAssay(obj) <- "ATAC"
counts <- tryCatch(GetAssayData(obj, assay="ATAC", layer="counts"),
                   error=function(e) GetAssayData(obj, assay="ATAC", slot="counts"))
gr <- granges(obj[["ATAC"]])
if (length(gr) != nrow(counts)) stop("ATAC ranges and count rows differ")
ncount <- Matrix::colSums(counts)
if (any(ncount <= 0)) stop("zero-depth cells present")

read_bed <- function(path) {
  x <- read.delim(path, header=FALSE, col.names=c("chr", "start", "end"))
  x <- x[order(x$chr, x$start, x$end), ]
  x$half <- ifelse((seq_len(nrow(x)) + 42L) %% 2L == 0L, "A", "B")
  x
}
raw <- list(A=matrix(0, ncol(counts), length(classes), dimnames=list(colnames(counts), classes)),
            B=matrix(0, ncol(counts), length(classes), dimnames=list(colnames(counts), classes)))
manifest <- list()
for (cl in classes) {
  bed <- read_bed(file.path(sigdir, paste0(cl, ".bed")))
  for (h in c("A", "B")) {
    b <- bed[bed$half == h, ]
    sig <- GRanges(b$chr, IRanges(b$start + 1L, b$end))
    ix <- unique(queryHits(findOverlaps(gr, sig, ignore.strand=TRUE)))
    if (!length(ix)) stop("no overlaps for ", cl, " half ", h)
    raw[[h]][, cl] <- Matrix::colSums(counts[ix, , drop=FALSE]) / ncount
    manifest[[length(manifest)+1L]] <- data.frame(class=cl, half=h,
      reference_intervals=nrow(b), query_bins=length(ix))
  }
}
calibrate <- function(m) {
  z <- log1p(1e4 * m)
  z <- z - rowMeans(z)
  z <- sweep(z, 2, colMeans(z), "-")
  sweep(z, 2, apply(z, 2, sd) + 1e-9, "/")
}
za <- calibrate(raw$A); zb <- calibrate(raw$B)
out <- data.frame(cell=colnames(counts), nCount=as.numeric(ncount), stringsAsFactors=FALSE)
for (cl in classes) {
  out[[paste0("score_A_", cl)]] <- za[, cl]
  out[[paste0("score_B_", cl)]] <- zb[, cl]
}
write.csv(out, outfile, row.names=FALSE)
write.csv(do.call(rbind, manifest), sub("\\.csv$", "_manifest.csv", outfile), row.names=FALSE)
cat(sid, "cells", nrow(out), "median nCount", median(ncount), "wrote", outfile, "\n")
