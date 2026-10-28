#!/usr/bin/env Rscript
# 5-kb single-cell chromatin object for one segmented SPACE-Tag-HD section.
#
# GenomeBinMatrix (5,000 bp) over the cell-level fragment file, EnsDb.Mmusculus.v79 annotation in UCSC/mm10
# style, then TF-IDF -> FindTopFeatures q70 -> SVD -> LSI components 2:30 -> UMAP -> Leiden (algorithm 4,
# resolution 0.8). Cells in clusters of fewer than 10 cells are removed; the clusters are not used further.
# The Space Ranger segmented_outputs matrix is gene expression, so the chromatin matrix is built here.
# usage: build_sc_object.R SID CELL_FRAGMENTS.bed.gz CENTROIDS.csv OUT.rds OUT_META.csv
suppressMessages({ library(Signac); library(Seurat); library(GenomicRanges)
  library(EnsDb.Mmusculus.v79); library(future) })
set.seed(42)
options(future.globals.maxSize = 150 * 1024^3)
plan("multisession", workers = 4)

args <- commandArgs(trailingOnly = TRUE)
SID <- args[1]; FRAG <- args[2]; CENT <- args[3]; OUTRDS <- args[4]; OUTCSV <- args[5]
BINSIZE <- 5000; QCUT <- "q70"; DIMS <- 2:30; RES <- 0.8; MINCELLS <- 10

cat("== annotation ==\n")
anno <- GetGRangesFromEnsDb(ensdb = EnsDb.Mmusculus.v79)
seqlevelsStyle(anno) <- "UCSC"
anno <- keepStandardChromosomes(anno, pruning.mode = "coarse")
genome(anno) <- "mm10"

cat("== centroids ==\n")
cent <- read.csv(CENT, stringsAsFactors = FALSE)
rownames(cent) <- cent$cell
md <- data.frame(pxl_col_in_fullres = cent$px, pxl_row_in_fullres = cent$py,
                 row.names = cent$cell)
cat("cells in geojson:", nrow(md), "\n")

cat("== fragments ==\n")
frags <- CreateFragmentObject(path = FRAG, cells = rownames(md), validate.fragments = FALSE)

cat("== GenomeBinMatrix", BINSIZE, "bp ==\n")
counts <- GenomeBinMatrix(fragments = frags, genome = seqlengths(anno),
                          binsize = BINSIZE, cells = rownames(md))
cat("matrix:", nrow(counts), "bins x", ncol(counts), "cells;",
    "nonzero:", length(counts@x), "\n")

assay <- CreateChromatinAssay(counts = counts, fragments = frags, annotation = anno)
obj <- CreateSeuratObject(counts = assay, assay = "ATAC", meta.data = md)
obj <- RenameCells(obj, new.names = as.character(unname(colnames(obj))))
cat("cells with >=1 fragment:", ncol(obj), "\n")
cat("median nCount_ATAC:", median(obj$nCount_ATAC), "  mean:", mean(obj$nCount_ATAC), "\n")

cat("== LSI ==\n")
obj <- RunTFIDF(obj)
obj <- FindTopFeatures(obj, min.cutoff = QCUT)
obj <- RunSVD(obj)
obj <- RunUMAP(obj, reduction = "lsi", dims = DIMS)
obj <- FindNeighbors(obj, reduction = "lsi", dims = DIMS)
obj <- FindClusters(obj, algorithm = 4, resolution = RES)

keep <- names(which(table(obj$seurat_clusters) >= MINCELLS))
obj <- subset(obj, idents = keep)
obj$seurat_clusters <- droplevels(obj$seurat_clusters)
cat("clusters kept:", length(keep), "  cells kept:", ncol(obj), "\n")
print(table(obj$seurat_clusters))

saveRDS(obj, OUTRDS)
write.csv(data.frame(cell = colnames(obj),
                     px = obj$pxl_col_in_fullres, py = obj$pxl_row_in_fullres,
                     nCount = obj$nCount_ATAC, nFeature = obj$nFeature_ATAC,
                     cluster = as.character(obj$seurat_clusters)),
          OUTCSV, row.names = FALSE)
cat("DONE", SID, "\n")
