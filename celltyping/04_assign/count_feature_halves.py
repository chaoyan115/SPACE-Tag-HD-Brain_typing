#!/usr/bin/env python3
"""Count deterministic feature halves from CELLS-level H3K27ac fragments.

ABC200 genes and specific Zu cCRE intervals are split independently within every reference class
using a seed-42 BLAKE2 hash. Fragment midpoints are counted with BED column-5 weights. No spatial,
MERFISH, CCF, or cell-type label input is accepted.
"""
import hashlib
import os
import re
import sys
import numpy as np
import pandas as pd

CLASSES = ["Excitatory", "Inhibitory", "Oligo_OPC", "Astro_Epen", "Vascular", "Immune"]
ZSETS = ["CTX_ExN", "HPF_ExN", "THAL_ExN", "AMY_ExN", "STR_PAL_GABA", "InN_tel",
         "Oligo_OPC", "Astro_Epen"]


def log(message):
    print(message, flush=True)


def feature_half(key):
    value = hashlib.blake2b(("seed42|" + key).encode(), digest_size=8).digest()
    return "A" if int.from_bytes(value, "little") % 2 == 0 else "B"


def merge_intervals(intervals):
    grouped = {}
    for chrom, start, end in intervals:
        grouped.setdefault(chrom, []).append((int(start), int(end)))
    out = {}
    for chrom, values in grouped.items():
        values.sort()
        starts, ends = [values[0][0]], [values[0][1]]
        for start, end in values[1:]:
            if start <= ends[-1]:
                ends[-1] = max(ends[-1], end)
            else:
                starts.append(start); ends.append(end)
        out[chrom] = (np.asarray(starts, np.int64), np.asarray(ends, np.int64))
    return out


def span_kb(intervals):
    return sum(int((ends - starts).sum()) for starts, ends in intervals.values()) / 1000.0


def load_gtf(path):
    genes = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip().split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            match = re.search(r'gene_id "([^".]+)', fields[8])
            if match:
                genes.setdefault(match.group(1), (fields[0], int(fields[3]), int(fields[4])))
    return genes


def build_sets(abc_dir, gtf_path, zu_dir):
    genes = load_gtf(gtf_path)
    sets, manifest = {}, []
    for celltype in CLASSES:
        frame = pd.read_csv(os.path.join(abc_dir, "class_genes_" + celltype + ".txt"), sep="\t").head(200)
        halves = {"A": [], "B": []}
        missing = 0
        for gene in frame.ensembl.astype(str):
            rec = genes.get(gene.split(".")[0])
            if rec is None:
                missing += 1
                continue
            chrom, start, end = rec
            halves[feature_half(celltype + "|" + gene)].append((chrom, max(0, start - 10000), end + 10000))
        for half in ("A", "B"):
            key = ("abc", celltype, half)
            sets[key] = merge_intervals(halves[half])
            manifest.append(dict(family="ABC200", reference_class=celltype, half=half,
                                 n_features=len(halves[half]), missing_features=missing,
                                 merged_kb=span_kb(sets[key])))
    for zset in ZSETS:
        path = os.path.join(zu_dir, zset + "_slop.bed")
        if not os.path.exists(path): path += ".gz"
        bed = pd.read_csv(path, sep="\t", header=None,
                          usecols=[0, 1, 2], names=["chrom", "start", "end"],
                          dtype={0: str, 1: np.int64, 2: np.int64})
        halves = {"A": [], "B": []}
        for row in bed.itertuples(index=False):
            fkey = "{}|{}|{}|{}".format(zset, row.chrom, row.start, row.end)
            halves[feature_half(fkey)].append((row.chrom, row.start, row.end))
        for half in ("A", "B"):
            key = ("cc", zset, half)
            sets[key] = merge_intervals(halves[half])
            manifest.append(dict(family="specific_Zu_cCRE", reference_class=zset, half=half,
                                 n_features=len(halves[half]), missing_features=0,
                                 merged_kb=span_kb(sets[key])))
    return sets, pd.DataFrame(manifest)


def main(sid, fragments, cells_path, abc_dir, gtf_path, zu_dir, output, manifest_path):
    cells = pd.read_csv(cells_path, usecols=["cell"])
    cell_index = cells.cell.str.extract(r"cellid_(\d+)")[0].astype(np.int64).to_numpy()
    if cells.cell.duplicated().any():
        raise RuntimeError("duplicated cells")
    n_index = int(cell_index.max()) + 1
    sets, manifest = build_sets(abc_dir, gtf_path, zu_dir)
    accum = {key: np.zeros(n_index, np.float64) for key in sets}
    totals = np.zeros(n_index, np.float64)
    log("{}: {} cells, {} interval sets".format(sid, len(cells), len(sets)))
    for row in manifest.itertuples(index=False):
        log("{} {} {} n={} kb={:.1f}".format(row.family, row.reference_class, row.half,
                                              row.n_features, row.merged_kb))

    streamed = 0
    for chunk in pd.read_csv(fragments, sep="\t", header=None, usecols=[0, 1, 2, 3, 4],
                             names=["chrom", "start", "end", "cell", "weight"], chunksize=8_000_000,
                             dtype={0: str, 1: np.int64, 2: np.int64, 3: str, 4: np.float64}):
        streamed += len(chunk)
        labels = chunk.cell.str.slice(7, 16).astype(np.int64).to_numpy()
        valid = labels < n_index
        labels = labels[valid]
        weights = chunk.weight.to_numpy()[valid]
        midpoints = ((chunk.start.to_numpy() + chunk.end.to_numpy()) // 2)[valid]
        chroms = chunk.chrom.to_numpy()[valid]
        np.add.at(totals, labels, weights)
        order = np.argsort(chroms, kind="stable")
        sorted_chroms = chroms[order]
        bounds = np.flatnonzero(np.r_[True, sorted_chroms[1:] != sorted_chroms[:-1], True])
        groups = [(sorted_chroms[bounds[i]], order[bounds[i]:bounds[i + 1]])
                  for i in range(len(bounds) - 1)]
        for key, intervals in sets.items():
            target = accum[key]
            for chrom, rows in groups:
                current = intervals.get(chrom)
                if current is None:
                    continue
                starts, ends = current
                mids = midpoints[rows]
                pos = np.searchsorted(starts, mids, side="right") - 1
                good = pos >= 0
                hit = np.zeros(len(mids), bool)
                hit[good] = mids[good] < ends[pos[good]]
                if hit.any():
                    np.add.at(target, labels[rows[hit]], weights[rows[hit]])
        log("streamed {:,} fragment rows".format(streamed))

    out = pd.DataFrame({"cell": cells.cell, "bed_frags": totals[cell_index]})
    for family, prefix in (("abc", "abc"), ("cc", "cc")):
        names = CLASSES if family == "abc" else ZSETS
        for half in ("A", "B"):
            for name in names:
                out["{}_{}_{}".format(prefix, half, name)] = accum[(family, name, half)][cell_index]
    if not np.isfinite(out.drop(columns="cell").to_numpy()).all():
        raise RuntimeError("nonfinite feature counts")
    out.to_csv(output, index=False)
    manifest.insert(0, "sample", sid)
    manifest.to_csv(manifest_path, index=False)
    log("wrote {} and {}".format(output, manifest_path))


if __name__ == "__main__":
    if len(sys.argv) != 9:
        raise SystemExit("usage: count_feature_halves.py SID FRAG CELLS ABC_DIR GTF ZU_DIR OUT MANIFEST")
    main(*sys.argv[1:])
