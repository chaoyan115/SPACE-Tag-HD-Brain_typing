#!/usr/bin/env python3
"""Blind equal-weight combination of Paired-Tag and ABC200 H3K27ac affinities.

Paired-Tag scores are the double-standardized scores from map_pairedtag.R. ABC200 is
fragments in the top 200 ABC genes per six-class label, using gene body +/- 10 kb, divided by
the merged interval span in kb and by cell nCount, then z-scored across cells. The two streams
are summed 1:1. No OT, MERFISH prior, CCF label, coordinates, or anatomy is read.
"""
import sys
import numpy as np
import pandas as pd

CLASSES = ["Excitatory", "Inhibitory", "Oligo_OPC", "Astro_Epen", "Vascular", "Immune"]


def zscore(v):
    v = np.nan_to_num(np.asarray(v, float))
    return (v - v.mean()) / (v.std() + 1e-9)


def confidence(a):
    e = np.exp(a - a.max(1, keepdims=True))
    return (e / e.sum(1, keepdims=True)).max(1)


def main(sid, pt_path, abc_path, kb_path, out_path):
    pt = pd.read_csv(pt_path)
    abc = pd.read_csv(abc_path)
    kb = pd.read_csv(kb_path, index_col=0)["kb"]
    d = pt.merge(abc, on="cell", how="inner", validate="one_to_one")
    if len(d) != len(pt):
        raise RuntimeError("ABC200 table does not cover every Paired-Tag cell")
    ncount = d["nCount"].replace(0, np.nan).values
    p = np.column_stack([d["score_" + c].values for c in CLASSES])
    a = np.column_stack([zscore(d["mk_" + c].values / float(kb[c]) / ncount) for c in CLASSES])
    combined = p + a
    labels = np.asarray(CLASSES)[combined.argmax(1)]
    out = d[["cell", "nCount"]].copy()
    out["pairedtag_abc200"] = labels
    out["confidence_pairedtag_abc200"] = confidence(combined)
    for j, c in enumerate(CLASSES):
        out["score_abc200_" + c] = a[:, j]
        out["score_pairedtag_abc200_" + c] = combined[:, j]
    out.to_csv(out_path, index=False)
    print(sid, "cells", len(out), "median nCount", float(np.nanmedian(ncount)))
    print(out.pairedtag_abc200.value_counts().reindex(CLASSES).fillna(0).astype(int).to_string())
    print("wrote", out_path)


if __name__ == "__main__":
    if len(sys.argv) != 6:
        raise SystemExit("usage: combine_abc.py SID PT.csv ABC.csv KB.csv OUT.csv")
    main(*sys.argv[1:])

