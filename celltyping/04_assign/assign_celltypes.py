#!/usr/bin/env python3
"""Six-class cell-type assignment with one-step spatial refinement (manuscript Fig. 3).

Molecular posterior: softmax over classes of the equal-weight sum of three standardized per-cell scores
(Paired-Tag H3K27ac signature, ABC top-200 marker genes, Zu et al. class-specific cCREs; Vascular and
Immune have no cCRE term). Each score is a fraction of the cell's counts, transformed as log(1 + 1e4 x)
before standardization; the Paired-Tag score is also centered within each cell (map_pairedtag.R). Spatial refinement: each cell is linked to its 20 nearest cells with weight
exp[-(d/d20)^2], where d20 is the distance to its 20th neighbour; links crossing tissue gaps (fewer than
75% of nine points along the link on tissue) are removed. The posterior is updated once,
log q = log p + lambda * (log m - log pi) with lambda = 1.0, m the weighted neighbour mean posterior and
pi the section mean, and class-wise multipliers then restore the section mean of every class.

usage: assign_celltypes.py SID PAIREDTAG.csv PAIREDTAG_ABC200.csv CCRE_SPECIFIC.csv CELLS_META.csv
                           SCALEFACTORS.json TISSUE_MASK.npz OUT_DIR
writes OUT_DIR/{SID}_celltypes_percell.csv.gz (cell, celltype, confidence, prob_<class>) and
       OUT_DIR/{SID}_celltypes_graph_qc.json
"""
import json
import os
import sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

CLASSES = ["Excitatory", "Inhibitory", "Oligo_OPC", "Astro_Epen", "Vascular", "Immune"]
CCRE = {
    "Excitatory": ["CTX_ExN", "HPF_ExN", "THAL_ExN", "AMY_ExN"],
    "Inhibitory": ["STR_PAL_GABA", "InN_tel"],
    "Oligo_OPC": ["Oligo_OPC"], "Astro_Epen": ["Astro_Epen"],
    "Vascular": [], "Immune": [],
}
K = 20
LAMBDA = 1.0


def zscore(vector):
    vector = np.nan_to_num(np.asarray(vector, float))
    return (vector - vector.mean()) / (vector.std() + 1e-9)


def softmax(score):
    shifted = score - score.max(axis=1, keepdims=True)
    value = np.exp(shifted)
    return value / value.sum(axis=1, keepdims=True)


def calibrate_columns(q, target, niter=500):
    multipliers = np.ones(q.shape[1], float)
    answer = q.copy()
    for _ in range(niter):
        answer = q * multipliers[None, :]
        answer /= answer.sum(axis=1, keepdims=True)
        ratio = target / np.maximum(answer.mean(axis=0), 1e-14)
        multipliers *= ratio
        multipliers /= np.exp(np.log(multipliers).mean())
        if np.max(np.abs(answer.mean(axis=0) - target)) < 1e-12:
            break
    answer = q * multipliers[None, :]
    return answer / answer.sum(axis=1, keepdims=True)


def refine(posterior, neighbors, weights, lam):
    local = np.empty_like(posterior)
    isolated = 0
    for i, (indices, current_weights) in enumerate(zip(neighbors, weights)):
        if len(indices) == 0:
            local[i] = posterior[i]
            isolated += 1
        else:
            current_weights = np.asarray(current_weights, float)
            local[i] = np.average(posterior[indices], axis=0, weights=current_weights)
    prior = posterior.mean(axis=0)
    logq = np.log(np.maximum(posterior, 1e-14))
    logq += lam * (np.log(np.maximum(local, 1e-14)) - np.log(np.maximum(prior, 1e-14))[None, :])
    logq -= logq.max(axis=1, keepdims=True)
    q = np.exp(logq); q /= q.sum(axis=1, keepdims=True)
    return calibrate_columns(q, prior), isolated


def filter_edges_by_tissue(src, dst, xy, tissue, hires_scale, threshold=0.75):
    allowed = np.ones(len(src), bool)
    tvalues = np.linspace(0.1, 0.9, 9)
    height, width = tissue.shape
    for start in range(0, len(src), 200_000):
        stop = min(start + 200_000, len(src))
        p0 = xy[src[start:stop], None, :]
        p1 = xy[dst[start:stop], None, :]
        points = (p0 * (1 - tvalues[None, :, None]) + p1 * tvalues[None, :, None]) * hires_scale
        xx = np.rint(points[:, :, 0]).astype(int)
        yy = np.rint(points[:, :, 1]).astype(int)
        inside = (xx >= 0) & (xx < width) & (yy >= 0) & (yy < height)
        support = np.zeros_like(inside)
        valid_y, valid_x = yy[inside], xx[inside]
        support[inside] = tissue[valid_y, valid_x]
        allowed[start:stop] = support.mean(axis=1) >= threshold
    return allowed


def edge_lists(ncells, src, dst, edge_weights):
    neighbors = [[] for _ in range(ncells)]
    weights = [[] for _ in range(ncells)]
    for i, j, weight in zip(src, dst, edge_weights):
        neighbors[int(i)].append(int(j)); weights[int(i)].append(float(weight))
    return [np.asarray(x, np.int64) for x in neighbors], [np.asarray(x, float) for x in weights]


def distance_graph(xy, mask_path, microns_per_pixel):
    mask_data = np.load(mask_path)
    tissue = mask_data["tissue"]
    hires_scale = float(mask_data["hires_scale"])
    distances, indices = cKDTree(xy).query(xy, k=K + 1)
    distances, indices = distances[:, 1:], indices[:, 1:]          # the focal cell is not its own neighbour
    d20 = np.maximum(distances[:, -1], 1e-9)
    src = np.repeat(np.arange(len(xy)), K)
    dst = indices.ravel()
    dist = distances.ravel()
    keep = filter_edges_by_tissue(src, dst, xy, tissue, hires_scale)
    removed = int((~keep).sum())
    src, dst, dist = src[keep], dst[keep], dist[keep]
    weight = np.exp(-np.square(dist / d20[src]))
    qc = dict(knn_edges=int(len(src)), knn_gap_edges_removed=removed,
              median_d20_um=float(np.median(d20) * microns_per_pixel))
    return edge_lists(len(xy), src, dst, weight), qc


def main(sid, pairedtag, combined, ccre_full, coordinates, scalefactors, mask, outdir):
    pt = pd.read_csv(pairedtag)
    combined = pd.read_csv(combined)
    ccre = pd.read_csv(ccre_full)
    coord = pd.read_csv(coordinates, usecols=["cell", "px", "py"])
    d = combined
    for current in (pt[["cell"] + ["score_" + c for c in CLASSES]], ccre, coord):
        d = d.merge(current, on="cell", how="inner", validate="one_to_one")
    if len(d) != len(combined):
        raise RuntimeError(sid + ": incomplete input merge")
    if d.cell.duplicated().any() or d[["px", "py"]].isna().any().any():
        raise RuntimeError(sid + ": invalid cells or coordinates")
    ncount = d.nCount.to_numpy(float)
    score_pt = np.column_stack([d["score_" + c].to_numpy(float) for c in CLASSES])
    score_abc = np.column_stack([d["score_abc200_" + c].to_numpy(float) for c in CLASSES])
    score_cc = np.zeros_like(score_pt)
    for j, celltype in enumerate(CLASSES):
        cols = ["cc_" + x for x in CCRE[celltype]]
        if cols:
            score_cc[:, j] = zscore(np.log1p(1e4 * d[cols].sum(axis=1).to_numpy(float) / ncount))
    p = softmax(score_pt + score_abc + score_cc)

    microns = float(json.load(open(scalefactors))["microns_per_pixel"])
    (neighbors, weights), qc = distance_graph(d[["px", "py"]].to_numpy(float), mask, microns)
    q, isolated = refine(p, neighbors, weights, LAMBDA)
    qc.update(sample=sid, cells=len(d), isolated_cells=int(isolated), k=K, lam=LAMBDA,
              labels_changed_by_refinement=float(np.mean(q.argmax(1) != p.argmax(1))))

    out = d[["cell"]].copy()
    out["celltype"] = np.asarray(CLASSES)[q.argmax(1)]
    out["confidence"] = q.max(1)
    for j, celltype in enumerate(CLASSES):
        out["prob_" + celltype] = q[:, j]
    os.makedirs(outdir, exist_ok=True)
    out.to_csv(os.path.join(outdir, sid + "_celltypes_percell.csv.gz"), index=False, compression="gzip")
    with open(os.path.join(outdir, sid + "_celltypes_graph_qc.json"), "w") as handle:
        json.dump(qc, handle, indent=2)
    print(json.dumps(qc, indent=2))
    print(out.celltype.value_counts().reindex(CLASSES).to_string(), flush=True)


if __name__ == "__main__":
    if len(sys.argv) != 9:
        raise SystemExit(__doc__)
    main(*sys.argv[1:])
