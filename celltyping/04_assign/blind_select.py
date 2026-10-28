#!/usr/bin/env python3
"""Blind atlas-free molecular and spatial cell-typing comparison.

This program intentionally has no MERFISH or CCF arguments. It selects a single common condition
across 2601 and 260816 using deterministic molecular feature halves only.
"""
import argparse
import json
import os
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree, Delaunay

CLASSES = ["Excitatory", "Inhibitory", "Oligo_OPC", "Astro_Epen", "Vascular", "Immune"]
CCRE = {
    "Excitatory": ["CTX_ExN", "HPF_ExN", "THAL_ExN", "AMY_ExN"],
    "Inhibitory": ["STR_PAL_GABA", "InN_tel"],
    "Oligo_OPC": ["Oligo_OPC"], "Astro_Epen": ["Astro_Epen"],
    "Vascular": [], "Immune": [],
}
FEATURES = ["area_um2", "perimeter_um", "eccentricity", "solidity",
            "hematoxylin_mean", "hematoxylin_sd"]
LAMBDAS = [0.25, 0.5, 1.0]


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


def js_divergence(a, b):
    midpoint = 0.5 * (a + b)
    value = 0.5 * np.sum(a * (np.log(np.maximum(a, 1e-14)) - np.log(np.maximum(midpoint, 1e-14))), axis=1)
    value += 0.5 * np.sum(b * (np.log(np.maximum(b, 1e-14)) - np.log(np.maximum(midpoint, 1e-14))), axis=1)
    return float(value.mean())


def macro_f1(a, b):
    scores = []
    for code in range(len(CLASSES)):
        tp = np.sum((a == code) & (b == code))
        fp = np.sum((a != code) & (b == code))
        fn = np.sum((a == code) & (b != code))
        denom = 2 * tp + fp + fn
        scores.append(2 * tp / denom if denom else 1.0)
    return float(np.mean(scores))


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


def build_graphs(xy, he_z, mask_path, microns_per_pixel):
    mask_data = np.load(mask_path)
    tissue = mask_data["tissue"]
    hires_scale = float(mask_data["hires_scale"])
    distances, indices = cKDTree(xy).query(xy, k=21)
    distances, indices = distances[:, 1:], indices[:, 1:]
    d20 = np.maximum(distances[:, -1], 1e-9)
    src_knn = np.repeat(np.arange(len(xy)), 20)
    dst_knn = indices.ravel()
    dist_knn = distances.ravel()
    keep_knn = filter_edges_by_tissue(src_knn, dst_knn, xy, tissue, hires_scale)
    removed_knn = int((~keep_knn).sum())
    src_knn, dst_knn, dist_knn = src_knn[keep_knn], dst_knn[keep_knn], dist_knn[keep_knn]
    g_knn = np.exp(-np.square(dist_knn / d20[src_knn]))

    triangles = Delaunay(xy).simplices
    undirected = np.vstack([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [0, 2]]])
    undirected.sort(axis=1)
    undirected = np.unique(undirected, axis=0)
    src_del = np.r_[undirected[:, 0], undirected[:, 1]]
    dst_del = np.r_[undirected[:, 1], undirected[:, 0]]
    dist_del = np.linalg.norm(xy[src_del] - xy[dst_del], axis=1)
    keep_del = filter_edges_by_tissue(src_del, dst_del, xy, tissue, hires_scale)
    removed_del = int((~keep_del).sum())
    src_del, dst_del, dist_del = src_del[keep_del], dst_del[keep_del], dist_del[keep_del]
    g_del = np.exp(-np.square(dist_del / d20[src_del]))

    def hweight(src, dst, z):
        delta = z[src] - z[dst]
        return np.exp(-np.sum(delta * delta, axis=1) / 12.0)

    rng = np.random.default_rng(42)
    perm = np.arange(len(xy))
    block = np.floor(xy * microns_per_pixel / 200.0).astype(int)
    block_frame = pd.DataFrame({"i": np.arange(len(xy)), "bx": block[:, 0], "by": block[:, 1]})
    for _, group in block_frame.groupby(["bx", "by"], sort=True):
        values = group.i.to_numpy()
        perm[values] = rng.permutation(values)
    he_perm = he_z[perm]

    graphs = {}
    graphs["uniform20"] = edge_lists(len(xy), src_knn, dst_knn, np.ones(len(src_knn)))
    graphs["distance20"] = edge_lists(len(xy), src_knn, dst_knn, g_knn)
    graphs["delaunay"] = edge_lists(len(xy), src_del, dst_del, g_del)
    graphs["he20"] = edge_lists(len(xy), src_knn, dst_knn, g_knn * hweight(src_knn, dst_knn, he_z))
    graphs["he_delaunay"] = edge_lists(len(xy), src_del, dst_del, g_del * hweight(src_del, dst_del, he_z))
    graphs["he20_perm"] = edge_lists(len(xy), src_knn, dst_knn, g_knn * hweight(src_knn, dst_knn, he_perm))
    graphs["he_delaunay_perm"] = edge_lists(len(xy), src_del, dst_del, g_del * hweight(src_del, dst_del, he_perm))
    qc = dict(knn_edges=int(len(src_knn)), delaunay_edges=int(len(src_del)),
              knn_gap_edges_removed=removed_knn, delaunay_gap_edges_removed=removed_del,
              median_d20_um=float(np.median(d20) * microns_per_pixel))
    return graphs, qc


def load_sample(row, table_dir):
    sid = row.sample_id
    pt = pd.read_csv(row.pairedtag)
    combined = pd.read_csv(row.combined)
    ccre = pd.read_csv(row.ccre_full)
    pt_half = pd.read_csv(os.path.join(table_dir, sid + "_pairedtag_halves.csv"))
    pt_half = pt_half[["cell"] + ["score_{}_{}".format(h, c) for h in ("A", "B") for c in CLASSES]]
    feature_half = pd.read_csv(os.path.join(table_dir, sid + "_feature_halves.csv"))
    he = pd.read_csv(os.path.join(table_dir, sid + "_he_features.csv"))
    coord = pd.read_csv(row.coordinates, usecols=["cell", "px", "py"])
    frames = [combined, pt[["cell"] + ["score_" + c for c in CLASSES]], ccre, pt_half, feature_half, he, coord]
    d = frames[0]
    for current in frames[1:]:
        d = d.merge(current, on="cell", how="inner", validate="one_to_one")
    if len(d) != len(combined):
        raise RuntimeError(sid + ": incomplete input merge")
    if d.cell.duplicated().any() or d[["px", "py"]].isna().any().any():
        raise RuntimeError(sid + ": invalid cells or coordinates")
    ncount = d.nCount.to_numpy(float)
    full_pt = np.column_stack([d["score_" + c].to_numpy(float) for c in CLASSES])
    full_abc = np.column_stack([d["score_abc200_" + c].to_numpy(float) for c in CLASSES])
    full_cc = np.zeros_like(full_pt)
    for j, celltype in enumerate(CLASSES):
        cols = ["cc_" + x for x in CCRE[celltype]]
        if cols:
            full_cc[:, j] = zscore(d[cols].sum(axis=1).to_numpy(float) / ncount)
    half_pt = {half: np.column_stack([d["score_{}_{}".format(half, c)].to_numpy(float) for c in CLASSES])
               for half in ("A", "B")}
    manifest = pd.read_csv(os.path.join(table_dir, sid + "_feature_half_manifest.csv"))
    half_abc, half_cc = {}, {}
    for half in ("A", "B"):
        abc = np.zeros_like(full_pt); cc = np.zeros_like(full_pt)
        for j, celltype in enumerate(CLASSES):
            kb = float(manifest.query("family == 'ABC200' and reference_class == @celltype and half == @half").merged_kb.iloc[0])
            abc[:, j] = zscore(d["abc_{}_{}".format(half, celltype)].to_numpy(float) / kb / ncount)
            cols = ["cc_{}_{}".format(half, x) for x in CCRE[celltype]]
            if cols:
                cc[:, j] = zscore(d[cols].sum(axis=1).to_numpy(float) / ncount)
        half_abc[half], half_cc[half] = abc, cc
    he_z = d[["z_" + name for name in FEATURES]].to_numpy(float)
    if not np.isfinite(he_z).all():
        raise RuntimeError(sid + ": nonfinite H&E features")
    microns = float(json.load(open(row.scalefactors))["microns_per_pixel"])
    graphs, graph_qc = build_graphs(d[["px", "py"]].to_numpy(float), he_z,
                                    os.path.join(table_dir, sid + "_tissue_mask.npz"), microns)
    stages = {"pairedtag": full_pt, "pairedtag_abc200": full_pt + full_abc,
              "pairedtag_abc200_ccrespec": full_pt + full_abc + full_cc}
    halves = {half: half_pt[half] + half_abc[half] + half_cc[half] for half in ("A", "B")}
    return d, stages, halves, graphs, graph_qc


def condition_metrics(sid, name, q, qa, qb, base, isolated, graph_qc):
    code, ca, cb = q.argmax(1), qa.argmax(1), qb.argmax(1)
    return dict(sample=sid, condition=name, mean_split_js=js_divergence(qa, qb),
                macro_split_f1=macro_f1(ca, cb), label_change=float(np.mean(code != base.argmax(1))),
                max_mass_error=float(np.max(np.abs(q.mean(axis=0) - base.mean(axis=0)))),
                isolated_cells=int(isolated), isolated_fraction=float(isolated / len(q)),
                knn_gap_edges_removed=graph_qc["knn_gap_edges_removed"],
                delaunay_gap_edges_removed=graph_qc["delaunay_gap_edges_removed"],
                finite=bool(np.isfinite(q).all() and np.isfinite(qa).all() and np.isfinite(qb).all()))


def run_sample(row, table_dir):
    sid = row.sample_id
    d, stages, halves, graphs, graph_qc = load_sample(row, table_dir)
    stage_post = {name: softmax(score) for name, score in stages.items()}
    p = stage_post["pairedtag_abc200_ccrespec"]
    pa, pb = softmax(halves["A"]), softmax(halves["B"])
    results = {"molecular_only": p}
    half_results = {"molecular_only": (pa, pb)}
    metrics = [condition_metrics(sid, "molecular_only", p, pa, pb, p, 0, graph_qc)]
    for graph_name, (neighbors, weights) in graphs.items():
        for lam in LAMBDAS:
            name = "{}_lambda{}".format(graph_name, str(lam).replace(".", "p"))
            q, isolated = refine(p, neighbors, weights, lam)
            qa, isolated_a = refine(pa, neighbors, weights, lam)
            qb, isolated_b = refine(pb, neighbors, weights, lam)
            if isolated != isolated_a or isolated != isolated_b:
                raise RuntimeError("isolated graph count changed across posterior inputs")
            results[name] = q; half_results[name] = (qa, qb)
            metrics.append(condition_metrics(sid, name, q, qa, qb, p, isolated, graph_qc))

    wide = d[["cell"]].copy()
    for stage, posterior in stage_post.items():
        wide["label_" + stage] = np.asarray(CLASSES)[posterior.argmax(1)]
        wide["confidence_" + stage] = posterior.max(1)
    for name, posterior in results.items():
        wide["label_" + name] = np.asarray(CLASSES)[posterior.argmax(1)]
        wide["confidence_" + name] = posterior.max(1)
        for j, celltype in enumerate(CLASSES):
            wide["prob_{}_{}".format(name, celltype)] = posterior[:, j]
    wide.to_csv(os.path.join(table_dir, sid + "_all_conditions_percell.csv.gz"), index=False,
                compression="gzip")
    return pd.DataFrame(metrics), results, d, graph_qc


def select_condition(metrics):
    metrics = metrics.copy()
    base = metrics.query("condition == 'molecular_only'").set_index("sample")
    metrics["relative_js_improvement"] = metrics.apply(
        lambda r: (base.loc[r["sample"], "mean_split_js"] - r["mean_split_js"]) /
                  base.loc[r["sample"], "mean_split_js"], axis=1)
    metrics["f1_improvement"] = metrics.apply(
        lambda r: r["macro_split_f1"] - base.loc[r["sample"], "macro_split_f1"], axis=1)
    metrics["eligible"] = ((metrics.mean_split_js < metrics.apply(lambda r: base.loc[r["sample"], "mean_split_js"] - 1e-6, axis=1)) &
                           (metrics.macro_split_f1 > metrics.apply(lambda r: base.loc[r["sample"], "macro_split_f1"] + 1e-6, axis=1)) &
                           (metrics.label_change <= 0.15) & (metrics.max_mass_error <= 1e-6) &
                           (metrics.isolated_cells == 0) & metrics.finite)
    metrics.loc[metrics.condition == "molecular_only", "eligible"] = True
    aggregate = (metrics.groupby("condition", as_index=False)
                 .agg(min_relative_js_improvement=("relative_js_improvement", "min"),
                      min_f1_improvement=("f1_improvement", "min"),
                      both_samples_eligible=("eligible", "all"),
                      max_label_change=("label_change", "max"),
                      max_mass_error=("max_mass_error", "max")))
    geometry = aggregate[(aggregate.both_samples_eligible) &
                         (aggregate.condition.str.match(r"^(uniform20|distance20|delaunay)_"))].copy()
    simplicity = {"uniform20": 0, "distance20": 1, "delaunay": 2}
    if len(geometry):
        geometry["lambda"] = geometry.condition.str.extract(r"lambda(.*)$")[0].str.replace("p", ".").astype(float)
        geometry["simplicity"] = geometry.condition.str.extract(r"^(uniform20|distance20|delaunay)")[0].map(simplicity)
        geometry = geometry.sort_values(["min_relative_js_improvement", "lambda", "simplicity"],
                                        ascending=[False, True, True])
        selected = geometry.iloc[0].condition
        status = "geometry"
    else:
        selected = "molecular_only"; status = "molecular_only"

    he = aggregate[(aggregate.both_samples_eligible) & aggregate.condition.str.match(r"^he(20|_delaunay)_") &
                   ~aggregate.condition.str.contains("perm")].copy()
    for candidate in he.condition:
        graph = "distance20" if candidate.startswith("he20_") else "delaunay"
        lam = candidate.split("lambda", 1)[1]
        comparator = graph + "_lambda" + lam
        permuted = ("he20_perm_lambda" if candidate.startswith("he20_") else "he_delaunay_perm_lambda") + lam
        passed = True
        for sample in metrics["sample"].unique():
            current = metrics.query("sample == @sample and condition == @candidate").iloc[0]
            control = metrics.query("sample == @sample and condition == @comparator").iloc[0]
            if not (current.mean_split_js < control.mean_split_js - 1e-6 and
                    current.macro_split_f1 > control.macro_split_f1 + 1e-6):
                passed = False
        perm = aggregate.query("condition == @permuted")
        if len(perm) and bool(perm.iloc[0].both_samples_eligible):
            passed = False
        if passed:
            current_score = float(aggregate.query("condition == @candidate").min_relative_js_improvement.iloc[0])
            selected_score = float(aggregate.query("condition == @selected").min_relative_js_improvement.iloc[0])
            if current_score > selected_score:
                selected = candidate; status = "he_promoted"
    return metrics, aggregate, selected, status


def main(args):
    os.makedirs(args.tables, exist_ok=True)
    samples = pd.read_csv(args.samples, sep="\t", dtype={"sample_id": str}).fillna("-")
    all_metrics, sample_results = [], {}
    graph_qc = {}
    for row in samples.itertuples(index=False):
        metric, results, cells, qc = run_sample(row, args.tables)
        all_metrics.append(metric); sample_results[row.sample_id] = (results, cells)
        graph_qc[row.sample_id] = qc
    metrics, aggregate, selected, status = select_condition(pd.concat(all_metrics, ignore_index=True))
    metrics.to_csv(os.path.join(args.tables, "blind_condition_metrics.csv"), index=False)
    aggregate.to_csv(os.path.join(args.tables, "blind_condition_ranking.csv"), index=False)
    for sid, (results, cells) in sample_results.items():
        posterior = results[selected]
        out = cells[["cell", "px", "py"]].copy()
        out["atlas_free_type"] = np.asarray(CLASSES)[posterior.argmax(1)]
        out["atlas_free_confidence"] = posterior.max(1)
        for j, celltype in enumerate(CLASSES):
            out["prob_" + celltype] = posterior[:, j]
        out.to_csv(os.path.join(args.tables, sid + "_atlas_free_selected_percell.csv"), index=False)
    metadata = dict(selected_condition=selected, selection_status=status, classes=CLASSES,
                    evidence_weights={"Excitatory": [1, 1, 1], "Inhibitory": [1, 1, 1],
                                      "Oligo_OPC": [1, 1, 1], "Astro_Epen": [1, 1, 1],
                                      "Vascular": [1, 1, 0], "Immune": [1, 1, 0]},
                    spatial_lambdas=LAMBDAS, feature_split_seed=42,
                    selection_inputs="query molecular feature halves only; no MERFISH or CCF",
                    graph_qc=graph_qc)
    with open(os.path.join(args.tables, "atlas_free_selected_condition.json"), "w") as handle:
        json.dump(metadata, handle, indent=2)
    print(json.dumps(metadata, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--samples", required=True)
    parser.add_argument("--tables", required=True)
    main(parser.parse_args())
