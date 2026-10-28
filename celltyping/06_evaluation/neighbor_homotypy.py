#!/usr/bin/env python3
"""Local cell-type homotypy in the MERFISH reference (Allen C57BL6J-638850, section 38).

For each cell, the fraction of its k nearest cells that share its class, against two nulls: labels
permuted across the section (global) or within each CCF division (region). Reported in the Methods as
same-class enrichment among the 20 nearest cells relative to the within-region permutation.

The region-conditioned null independently permutes class labels within each CCF division. It
therefore preserves exact class composition per anatomical division while destroying local spatial
arrangement. The global null preserves only section-wide composition.
"""
import os
import sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
import matplotlib.pyplot as plt

CLASSES = ["Excitatory", "Inhibitory", "Oligo_OPC", "Astro_Epen", "Vascular", "Immune"]
FOCUS = ["Excitatory", "Inhibitory", "Oligo_OPC"]
KS = [1, 5, 10, 20]
NPERM = 100
SEED = 42
def coarse_class(v):
    s = v.astype(str)
    out = np.full(len(s), None, dtype=object)
    out[s.str.contains("Glut", na=False) & ~s.str.contains("GABA", na=False)] = "Excitatory"
    out[s.str.contains("GABA", na=False)] = "Inhibitory"
    out[s.str.startswith("30 ", na=False)] = "Astro_Epen"
    out[s.str.startswith("31 ", na=False)] = "Oligo_OPC"
    out[s.str.startswith("33 ", na=False)] = "Vascular"
    out[s.str.startswith("34 ", na=False)] = "Immune"
    return out


def load_merfish(path):
    use = ["brain_section_label", "class", "y_ccf", "z_ccf", "parcellation_division"]
    chunks = []
    for x in pd.read_csv(path, usecols=use, chunksize=300000):
        q = x[x.brain_section_label.eq("C57BL6J-638850.38")].copy()
        if len(q): chunks.append(q)
    d = pd.concat(chunks, ignore_index=True)
    d["label"] = coarse_class(d["class"])
    d = d[d.label.notna() & d.y_ccf.notna() & d.z_ccf.notna()].copy()
    d["region"] = d.parcellation_division.fillna("unassigned").astype(str)
    return d[["label", "region", "y_ccf", "z_ccf"]].rename(columns={"y_ccf": "x", "z_ccf": "y"})


def stat(code, nb):
    match = code[:, None] == code[nb]
    cumulative = np.cumsum(match, axis=1)
    ans = np.empty((len(CLASSES) + 1, len(KS)), float)
    for j, k in enumerate(KS):
        ans[0, j] = cumulative[:, k - 1].mean() / k
        for ci in range(len(CLASSES)):
            q = code == ci
            ans[ci + 1, j] = cumulative[q, k - 1].mean() / k if q.any() else np.nan
    return ans


def transition(code, nearest):
    a = np.bincount(code * len(CLASSES) + code[nearest], minlength=len(CLASSES) ** 2)
    a = a.reshape(len(CLASSES), len(CLASSES)).astype(float)
    return a / np.maximum(a.sum(axis=1, keepdims=True), 1)


def analyze(d, dataset, method, rng):
    code = pd.Categorical(d.label, categories=CLASSES).codes.astype(np.int16)
    xy = d[["x", "y"]].to_numpy(float)
    distance, query = cKDTree(xy).query(xy, k=max(KS) + 1)
    nb = query[:, 1:]; distance = distance[:, 1:]
    observed = stat(code, nb); trans_obs = transition(code, nb[:, 0])
    groups = [ix for _, ix in pd.Series(np.arange(len(d))).groupby(d.region.to_numpy())]
    global_null = np.empty((NPERM,) + observed.shape, float)
    region_null = np.empty_like(global_null)
    trans_global = np.empty((NPERM, len(CLASSES), len(CLASSES)), float)
    trans_region = np.empty_like(trans_global)
    for rep in range(NPERM):
        pg = rng.permutation(code)
        pr = code.copy()
        for ix in groups: pr[ix] = rng.permutation(pr[ix])
        global_null[rep] = stat(pg, nb); region_null[rep] = stat(pr, nb)
        trans_global[rep] = transition(pg, nb[:, 0]); trans_region[rep] = transition(pr, nb[:, 0])
    labels = ["ALL"] + CLASSES
    rows = []
    for ci, celltype in enumerate(labels):
        for j, k in enumerate(KS):
            rg = global_null[:, ci, j]; rr = region_null[:, ci, j]
            rows.append(dict(dataset=dataset, method=method, celltype=celltype, k=k,
                             observed=observed[ci, j], global_null_mean=rg.mean(),
                             global_null_sd=rg.std(ddof=1), region_null_mean=rr.mean(),
                             region_null_sd=rr.std(ddof=1),
                             enrichment_global=observed[ci, j] / rg.mean(),
                             enrichment_region=observed[ci, j] / rr.mean(),
                             z_region=(observed[ci, j] - rr.mean()) / (rr.std(ddof=1) + 1e-12),
                             n_cells=len(d)))
    tr_rows = []
    tg = trans_global.mean(axis=0); tr = trans_region.mean(axis=0)
    for i, center in enumerate(CLASSES):
        for j, neighbor in enumerate(CLASSES):
            tr_rows.append(dict(dataset=dataset, method=method, center=center, neighbor=neighbor,
                                observed=trans_obs[i, j], global_null=tg[i, j], region_null=tr[i, j],
                                enrichment_region=trans_obs[i, j] / (tr[i, j] + 1e-300)))
    dist_rows = [dict(dataset=dataset, method=method, k=k,
                      median_distance=float(np.median(distance[:, k - 1])),
                      p10_distance=float(np.quantile(distance[:, k - 1], 0.1)),
                      p90_distance=float(np.quantile(distance[:, k - 1], 0.9))) for k in KS]
    print(dataset, method, "n", len(d), "same-type region enrichment k20",
          {c: round(rows[(CLASSES.index(c) + 1) * len(KS) + 3]["enrichment_region"], 3) for c in FOCUS},
          flush=True)
    return pd.DataFrame(rows), pd.DataFrame(tr_rows), pd.DataFrame(dist_rows)


def plots(summary, transition_table, distance_table, figdir):
    mer = summary[summary.dataset.eq("MERFISH")]
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.8), sharex=True, constrained_layout=True)
    for ax, celltype in zip(axes, FOCUS):
        q = mer[mer.celltype.eq(celltype)].sort_values("k")
        ax.plot(q.k, q.observed, "o-", color="#222222", label="observed")
        ax.plot(q.k, q.global_null_mean, "o--", color="#999999", label="global null")
        ax.plot(q.k, q.region_null_mean, "o--", color="#D55E00", label="within-region null")
        ax.set_title(celltype); ax.set_xlabel("nearest neighbors, k"); ax.set_ylim(bottom=0)
        ax.grid(color="#DDDDDD", linewidth=0.6)
    axes[0].set_ylabel("fraction of neighbors with same class")
    axes[-1].legend(frameon=False, fontsize=8)
    fig.suptitle("MERFISH section 38 local homotypy")
    fig.savefig(os.path.join(figdir, "merfish_section38_neighbor_homotypy.png"), dpi=300, facecolor="white")
    plt.close(fig)

    tr = transition_table[transition_table.dataset.eq("MERFISH")]
    obs = tr.pivot(index="center", columns="neighbor", values="observed").reindex(index=CLASSES, columns=CLASSES)
    enr = tr.pivot(index="center", columns="neighbor", values="enrichment_region").reindex(index=CLASSES, columns=CLASSES)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.7), constrained_layout=True)
    for ax, a, title, cmap, vmin, vmax in [(axes[0], obs.values, "nearest-neighbor fraction", "Blues", 0, np.nanmax(obs.values)),
                                           (axes[1], enr.values, "enrichment vs within-region null", "RdBu_r", 0, max(2, np.nanmax(enr.values)))]:
        im = ax.imshow(a, cmap=cmap, vmin=vmin, vmax=vmax)
        ax.set_xticks(range(6)); ax.set_xticklabels(CLASSES, rotation=35, ha="right", fontsize=8)
        ax.set_yticks(range(6)); ax.set_yticklabels(CLASSES, fontsize=8)
        ax.set_xlabel("nearest-neighbor class"); ax.set_ylabel("central-cell class"); ax.set_title(title)
        for i in range(6):
            for j in range(6): ax.text(j, i, "{:.2f}".format(a[i, j]), ha="center", va="center", fontsize=7)
        fig.colorbar(im, ax=ax)
    fig.suptitle("MERFISH section 38 immediate-neighbor classes")
    fig.savefig(os.path.join(figdir, "merfish_section38_nn_transition.png"), dpi=300, facecolor="white")
    plt.close(fig)

    mer_dist = distance_table[distance_table.dataset.eq("MERFISH")].copy()
    mer_dist[["median_distance", "p10_distance", "p90_distance"]] *= 1000
    mer_dist.to_csv(os.path.join(os.path.dirname(figdir), "tables", "merfish_section38_neighbor_distance_um.csv"), index=False)


def main(out, merfish_path):
    tab = os.path.join(out, "tables"); figdir = os.path.join(out, "figures")
    os.makedirs(tab, exist_ok=True); os.makedirs(figdir, exist_ok=True)
    rng = np.random.default_rng(SEED)
    all_summary = []; all_transition = []; all_distance = []
    datasets = [(load_merfish(merfish_path), "MERFISH", "MERFISH")]
    for d, dataset, method in datasets:
        s, t, dist = analyze(d, dataset, method, rng)
        all_summary.append(s); all_transition.append(t); all_distance.append(dist)
    summary = pd.concat(all_summary, ignore_index=True)
    transition_table = pd.concat(all_transition, ignore_index=True)
    distance_table = pd.concat(all_distance, ignore_index=True)
    summary.to_csv(os.path.join(tab, "neighbor_homotypy_summary.csv"), index=False)
    transition_table.to_csv(os.path.join(tab, "nearest_neighbor_transition.csv"), index=False)
    distance_table.to_csv(os.path.join(tab, "neighbor_distance_native_units.csv"), index=False)
    plots(summary, transition_table, distance_table, figdir)
    print("wrote neighborhood tables and figures", flush=True)


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--plot-only":
        out = sys.argv[2]
        tab = os.path.join(out, "tables")
        plots(pd.read_csv(os.path.join(tab, "neighbor_homotypy_summary.csv")),
              pd.read_csv(os.path.join(tab, "nearest_neighbor_transition.csv")),
              pd.read_csv(os.path.join(tab, "neighbor_distance_native_units.csv")),
              os.path.join(out, "figures"))
    elif len(sys.argv) == 3:
        main(*sys.argv[1:])
    else:
        raise SystemExit("usage: neighbor_homotypy.py OUT MERFISH_SLIM.csv.gz\n"
                         "   or: neighbor_homotypy.py --plot-only OUT")
