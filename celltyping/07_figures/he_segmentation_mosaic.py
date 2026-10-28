#!/usr/bin/env python3
"""H&E + cell-segmentation + cell-type mosaic figure for both sections (Fig. 3a, a', a'').

Left: H&E of the capture area with two numbered boxes. Right, per region: H&E (zoom) | mask over H&E |
segmentation mosaic | cell-type mosaic. Polygons are the Space Ranger cell segmentation. Cell types come from one
atlas_free_spatial condition; five classes are coloured and every other cell (Immune, or no call) is 'Untyped'.

REGION_MODE=enriched (default): one window per class in ENRICH (default Excitatory and Oligo_OPC), each the gap-free
window with the highest fraction of that class under the plotted condition. These are deliberately the MOST enriched
windows, so they illustrate local composition and are not representative of the section; the table records the
section-wide fraction beside each window's fraction.
REGION_MODE=anatomy: the earlier rule below.
Region choice is a stated rule, not a hand pick (override with REGIONS_JSON='{"2601": [[cx,cy],[cx,cy]], ...}', full-res
px in the displayed frame):
  Region 1 = grey matter: gap-free window that is >= 98% Isocortex, nearest to the median position of all Isocortex
             cells (mid-cortex; this avoids the midline fissure that the densest window sits on).
  Region 2 = white-matter border: gap-free window closest to half fiber-tract, half grey-matter cells.
usage: he_segmentation_mosaic.py TABLE_DIR OUTDIR SR_OUTS_2601 SR_OUTS_260816 CONDITION [CONDITION ...]
       TABLE_DIR holds {sid}_cells_ccf.csv and {sid}_all_conditions_percell.csv.gz; SR_OUTS = Space Ranger outs/
       of the segmented run (H&E hires image, cell_segmentations.geojson, scalefactors). Fig. 3: af_distance20_lambda1p0
"""
import sys, os, json, re
import numpy as np, pandas as pd
from scipy.ndimage import uniform_filter
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.patches import Rectangle, Patch
from matplotlib.backends.backend_pdf import PdfPages
from shapely.geometry import Polygon, box
Image.MAX_IMAGE_PIXELS = None
matplotlib.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "DejaVu Sans"})

SAMPLES = {   # orient: how the H&E and polygons are turned to dorsal-up; outs filled in from the command line
    "2601": dict(outs=None, orient="flipud", title="2601"),
    "260816": dict(outs=None, orient="rot180", title="260816"),
}
TYPE_COL = {"Excitatory": "#3b6fb6", "Inhibitory": "#e08a2b", "Oligo_OPC": "#2ca02c", "Astro_Epen": "#9467bd", "Vascular": "#8c564b"}
NA_COL, UNI, MASK_EDGE, MASK_LW, MEDGE, MLW = "#dcdcdc", "#e0a458", "#FFC107", 0.5, "white", 0.35
HALF = 620          # half window, full-res px (window ~ 427 um)
ENRICH = os.environ.get("ENRICH", "Excitatory,Oligo_OPC").split(",")     # one window per class; e.g. ENRICH=Excitatory,Inhibitory,Oligo_OPC for three
SHORT = {"Excitatory": "Exc", "Inhibitory": "Inh", "Oligo_OPC": "Oligo", "Astro_Epen": "Astro", "Vascular": "Vasc"}
COV1, COV2 = 0.965, 0.93

def cn(x):
    m = re.search(r"(\d+)", str(x).split("-")[0]); return int(m.group(1)) if m else -1

def load_sample(sid, A):
    S = SAMPLES[sid]; outs = S["outs"]
    sf = json.load(open(f"{outs}/segmented_outputs/spatial/scalefactors_json.json")); shs = float(sf["tissue_hires_scalef"]); mpp = float(sf.get("microns_per_pixel", np.nan))
    img = np.asarray(Image.open(f"{outs}/spatial/tissue_hires_image.png").convert("RGB"))
    Hpx, Wpx = img.shape[0] / shs, img.shape[1] / shs
    img = img[::-1].copy() if S["orient"] == "flipud" else img[::-1, ::-1].copy()
    def turn(c):
        c = c.copy(); c[:, 1] = Hpx - c[:, 1]
        if S["orient"] == "rot180": c[:, 0] = Wpx - c[:, 0]
        return c
    polys, ids = [], []
    for f in json.load(open(f"{outs}/segmented_outputs/cell_segmentations.geojson"))["features"]:
        try: c = np.asarray(f["geometry"]["coordinates"][0], float)
        except Exception: continue
        cid = f.get("properties", {}).get("cell_id")
        if c.ndim != 2 or len(c) < 3 or cid is None: continue
        polys.append(turn(c)); ids.append(int(cid))
    ids = np.asarray(ids); cents = np.asarray([p.mean(0) for p in polys])
    reg = pd.read_csv(f"{A}/{sid}_cells_ccf.csv", usecols=["cell", "ccf_region"]).rename(columns={"ccf_region": "region"})
    region = pd.Series(reg.region.values, index=reg.cell.map(cn)).reindex(ids).to_numpy(dtype=object)
    print(f"[{sid}] H&E hires {img.shape}, scale {shs:.4f}, full-res {Wpx:.0f} x {Hpx:.0f} px, {mpp:.4f} um/px; {len(polys):,} cell polygons; region known for {pd.notna(region).sum():,}", flush=True)
    return dict(img=img, shs=shs, mpp=mpp, Hpx=Hpx, Wpx=Wpx, polys=polys, ids=ids, cents=cents, region=region)

def pick_regions(sid, D):
    over = json.loads(os.environ.get("REGIONS_JSON", "{}")).get(sid)
    if over: return [tuple(v) for v in over], ["manual", "manual"]
    c, reg, img, shs = D["cents"], D["region"], D["img"], D["shs"]; fb = HALF / 5.0
    xe = np.arange(c[:, 0].min(), c[:, 0].max() + fb, fb); ye = np.arange(c[:, 1].min(), c[:, 1].max() + fb, fb)
    def H(mask): return np.histogram2d(c[mask, 0], c[mask, 1], bins=[xe, ye])[0]
    allm = np.ones(len(c), bool); WB = 10; S = lambda h: uniform_filter(h, size=WB, mode="constant") * WB * WB
    n = S(H(allm)); cov = uniform_filter((H(allm) > 0).astype(float), size=WB, mode="constant")
    iso = S(H(reg == "Isocortex")); fib = S(H(reg == "fiber_tracts"))
    grey = S(H(np.isin(reg.astype(str), ["Isocortex", "STR", "HPF", "TH", "HY", "CTXsp", "OLF", "PAL"])))
    xc, yc = 0.5 * (xe[:-1] + xe[1:]), 0.5 * (ye[:-1] + ye[1:])
    def bright(cx, cy):
        cc = img[max(0, int((cy - HALF) * shs)):int((cy + HALF) * shs), max(0, int((cx - HALF) * shs)):int((cx + HALF) * shs)].astype(float) / 255
        if cc.size == 0: return 1.0
        return float(((cc.max(2) > 0.85) & ((cc.max(2) - cc.min(2)) / (cc.max(2) + 1e-6) < 0.12)).mean())
    with np.errstate(divide="ignore", invalid="ignore"):
        f_iso = iso / n; f_fib = fib / n; f_grey = grey / n
    def best(score, ok, what):
        idx = np.argwhere(ok); order = np.argsort(-score[ok])
        for k in order[:400]:
            i, j = idx[k]
            if bright(xc[i], yc[j]) <= 0.05: return (float(xc[i]), float(yc[j])), "{}: {:.0f} cells, {:.0f}% Isocortex, {:.0f}% fiber tracts, coverage {:.3f}".format(what, n[i, j], 100 * f_iso[i, j], 100 * f_fib[i, j], cov[i, j])
        raise RuntimeError(f"{sid}: no window satisfies the rule for {what}")
    mx, my = np.median(c[reg == "Isocortex", 0]), np.median(c[reg == "Isocortex", 1])
    w1, d1 = best(-np.hypot(xc[:, None] - mx, yc[None, :] - my), (cov >= COV1) & (f_iso >= 0.98), "grey matter")
    w2, d2 = best(np.minimum(f_fib, f_grey) + 1e-6 * n, (cov >= COV2) & (f_fib + f_grey >= 0.95) & (f_fib > 0.2), "white-matter border")
    return [w1, w2], [d1, d2]

def pick_enriched(sid, D, types):
    """One window per class in ENRICH: highest class fraction among gap-free, non-overlapping, tissue-interior windows."""
    c, img, shs = D["cents"], D["img"], D["shs"]; fb = HALF / 5.0; WB = 10
    xe = np.arange(c[:, 0].min(), c[:, 0].max() + fb, fb); ye = np.arange(c[:, 1].min(), c[:, 1].max() + fb, fb)
    H = lambda m: np.histogram2d(c[m, 0], c[m, 1], bins=[xe, ye])[0]; S = lambda h: uniform_filter(h, size=WB, mode="constant") * WB * WB
    allh = H(np.ones(len(c), bool)); n = S(allh); cov = uniform_filter((allh > 0).astype(float), size=WB, mode="constant")
    xc, yc = 0.5 * (xe[:-1] + xe[1:]), 0.5 * (ye[:-1] + ye[1:])
    def bright(cx, cy):
        cc = img[max(0, int((cy - HALF) * shs)):int((cy + HALF) * shs), max(0, int((cx - HALF) * shs)):int((cx + HALF) * shs)].astype(float) / 255
        return 1.0 if cc.size == 0 else float(((cc.max(2) > 0.85) & ((cc.max(2) - cc.min(2)) / (cc.max(2) + 1e-6) < 0.12)).mean())
    wins, desc = [], []
    for cl in ENRICH:
        with np.errstate(divide="ignore", invalid="ignore"): fr = S(H(types == cl)) / n
        ok = (cov >= COV1) & (n >= 250); idx = np.argwhere(ok); order = np.argsort(-fr[ok]); found = False
        for k in order[:3000]:
            i, j = idx[k]; w = (float(xc[i]), float(yc[j]))
            if any(abs(w[0] - v[0]) < 2 * HALF and abs(w[1] - v[1]) < 2 * HALF for v in wins) or bright(*w) > 0.05: continue
            wins.append(w); desc.append("{}-enriched: {:.0f} cells, {:.0f}% {} (section-wide {:.0f}%), coverage {:.3f}".format(cl, n[i, j], 100 * fr[i, j], cl, 100 * np.mean(types == cl), cov[i, j])); found = True; break
        if not found: raise RuntimeError(f"{sid}: no window found for {cl}")
    return wins, desc

def clip_polys(polys, idx, x0, x1, y0, y1):
    b = box(x0, y0, x1, y1); out, src = [], []
    for t in idx:
        try: g = Polygon(polys[t]).buffer(0).intersection(b)
        except Exception: continue
        for part in getattr(g, "geoms", [g]):
            if part.geom_type == "Polygon" and part.area > 1: out.append(np.asarray(part.exterior.coords)); src.append(t)
    return out, np.asarray(src, int)

SCALE_OVERVIEW_UM, SCALE_ZOOM_UM = 1000, 100      # scale bar lengths

def scalebar(ax, xr, yr, um, mpp, corner="lower right", box=True):
    """Black scale bar of `um` microns in data coordinates (full-res px; y axis inverted), with its label.
    A white box behind it keeps it readable on H&E. Vector objects, editable in Illustrator."""
    x0, x1 = xr; ytop, ybot = min(yr), max(yr); w, h = x1 - x0, ybot - ytop
    L = um / mpp; pad = 0.05 * w; thick = 0.016 * h
    xs = x0 + pad if corner == "lower left" else x1 - pad - L
    yb = ybot - 0.05 * h
    label = "{:g} mm".format(um / 1000) if um >= 1000 else "{:g} µm".format(um)
    if box:
        ax.add_patch(Rectangle((xs - 0.02 * w, yb - thick - 0.105 * h), L + 0.04 * w, 0.105 * h + thick + 0.025 * h,
                               facecolor="white", edgecolor="none", alpha=0.85, zorder=6, clip_on=False))
    ax.add_patch(Rectangle((xs, yb - thick), L, thick, facecolor="black", edgecolor="none", zorder=7, clip_on=False))
    ax.text(xs + L / 2, yb - thick - 0.012 * h, label, ha="center", va="bottom", fontsize=7, fontweight="bold", zorder=8, clip_on=False)

def frame(ax, xr, yr):
    ax.set_xlim(*xr); ax.set_ylim(*yr); ax.set_xticks([]); ax.set_yticks([]); ax.set_aspect("equal"); ax.patch.set_visible(False)
    for sp in ax.spines.values(): sp.set_visible(False)
    ax.add_patch(Rectangle((0, 0), 1, 1, transform=ax.transAxes, fill=False, edgecolor="#333333", linewidth=0.6, zorder=5, clip_on=False))

def figure(sid, D, wins, cond, types, rows):
    img, shs, polys, cents, ids = D["img"], D["shs"], D["polys"], D["cents"], D["ids"]
    cols = np.array([TYPE_COL.get(t, NA_COL) for t in types])
    marg = 0.03 * (cents[:, 0].max() - cents[:, 0].min()); bx0, bx1 = cents[:, 0].min() - marg, cents[:, 0].max() + marg; by0, by1 = cents[:, 1].min() - marg, cents[:, 1].max() + marg
    nr = len(wins); fh = 2.33 * nr + 0.75
    fig = plt.figure(figsize=(12.4, fh)); gs = fig.add_gridspec(nr, 6, width_ratios=[1.55, 0.09, 1, 1, 1, 1], wspace=0.06, hspace=0.10, left=0.02, right=0.99, top=1 - 0.42 / fh, bottom=0.62 / fh)
    axf = fig.add_subplot(gs[:, 0]); c0, c1, r0, r1 = [int(max(0, v * shs)) for v in (bx0, bx1, by0, by1)]
    ov = Image.fromarray(img[r0:r1, c0:c1]); ov.thumbnail((1500, 1500), Image.LANCZOS)      # the overview needs ~1500 px, not the full hires image
    axf.imshow(np.asarray(ov), extent=[c0 / shs, c1 / shs, r1 / shs, r0 / shs], interpolation="none", clip_on=False)
    for k, (cx, cy) in enumerate(wins):
        axf.add_patch(Rectangle((cx - HALF, cy - HALF), 2 * HALF, 2 * HALF, fill=False, ec="#111111", lw=0.9, clip_on=False))
        axf.text(cx - HALF, cy - HALF - 150, str(k + 1), color="#111111", fontsize=13, fontweight="bold", ha="left", va="bottom")
    frame(axf, (c0 / shs, c1 / shs), (r1 / shs, r0 / shs)); axf.set_title("H&E Imaging", fontsize=11)
    scalebar(axf, (c0 / shs, c1 / shs), (r0 / shs, r1 / shs), SCALE_OVERVIEW_UM, D["mpp"], corner="lower left", box=False)
    titles = ["H&E (zoom)", "mask over H&E", "segmentation mosaic", "Cell type mosaic"]
    for k, (cx, cy) in enumerate(wins):
        x0, x1, y0, y1 = cx - HALF, cx + HALF, cy - HALF, cy + HALF
        crop = img[max(0, int(round(y0 * shs))):int(round(y1 * shs)), max(0, int(round(x0 * shs))):int(round(x1 * shs))]
        near = np.where((cents[:, 0] > x0 - 150) & (cents[:, 0] < x1 + 150) & (cents[:, 1] > y0 - 150) & (cents[:, 1] < y1 + 150))[0]
        P, src = clip_polys(polys, near, x0, x1, y0, y1)
        inside = np.where((cents[:, 0] >= x0) & (cents[:, 0] <= x1) & (cents[:, 1] >= y0) & (cents[:, 1] <= y1))[0]
        ax = [fig.add_subplot(gs[k, j]) for j in range(2, 6)]
        for a in ax[:2]: a.imshow(crop, extent=[x0, x1, y1, y0], interpolation="none", clip_on=False)
        ax[1].add_collection(PolyCollection(P, facecolors="none", edgecolors=MASK_EDGE, linewidths=MASK_LW, clip_on=False))
        ax[2].add_collection(PolyCollection(P, facecolors=UNI, edgecolors=MEDGE, linewidths=MLW, clip_on=False))
        ax[3].add_collection(PolyCollection(P, facecolors=cols[src], edgecolors=MEDGE, linewidths=MLW, clip_on=False))
        for j, a in enumerate(ax):
            frame(a, (x0, x1), (y1, y0))
            if k == 0: a.set_title(titles[j], fontsize=11)
        ax[0].set_ylabel("Region{}".format(k + 1), fontsize=11)
        scalebar(ax[0], (x0, x1), (y0, y1), SCALE_ZOOM_UM, D["mpp"], corner="lower right")
        ax[2].text(0.02, 0.02, "{} cells".format(len(inside)), transform=ax[2].transAxes, fontsize=6, fontweight="bold", va="bottom", ha="left",
                   bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.8))
        t = pd.Series(types[inside]).fillna("no call")
        top = t[t.isin(TYPE_COL)].value_counts(normalize=False)
        ax[3].text(0.02, 0.02, "  ".join("{} {:.0f}%".format(SHORT[c], 100.0 * v / len(inside)) for c, v in top.iloc[:2].items()), transform=ax[3].transAxes, fontsize=6, fontweight="bold",
                   va="bottom", ha="left", bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85))
        r = dict(sample=sid, condition=cond, region=k + 1, cx=cx, cy=cy, window_um=2 * HALF * D["mpp"], n_cells=len(inside), n_untyped=int((~t.isin(TYPE_COL)).sum()), n_immune=int((t == "Immune").sum()), n_no_call=int((t == "no call").sum()))
        r.update({"n_" + c: int((t == c).sum()) for c in TYPE_COL}); r.update({"frac_" + c: float((t == c).mean()) for c in TYPE_COL}); r.update({"section_frac_" + c: float(np.mean(types == c)) for c in TYPE_COL}); rows.append(r)
    fig.legend(handles=[Patch(fc=c, ec="none", label=t) for t, c in TYPE_COL.items()] + [Patch(fc=NA_COL, ec="none", label="Untyped")],
               loc="lower right", bbox_to_anchor=(0.99, 0.0), ncol=3, fontsize=10, frameon=True, handlelength=1.6, columnspacing=1.6)
    fig.text(0.02, 0.12 / fh, "{} H3K27ac SPACE-Tag-HD. Cell types: {}. Untyped = Immune or no call.{}".format(SAMPLES[sid]["title"], cond,
             " Windows = highest local fraction of {}.".format(" and ".join(ENRICH)) if os.environ.get("REGION_MODE", "enriched") == "enriched" else ""), fontsize=7, color="#555555", ha="left", va="bottom")
    return fig

def main(A, out, outs_2601, outs_260816, *conds):
    SAMPLES["2601"]["outs"] = outs_2601.rstrip("/"); SAMPLES["260816"]["outs"] = outs_260816.rstrip("/")
    os.makedirs(out + "/figures/he_mosaic", exist_ok=True); os.makedirs(out + "/tables", exist_ok=True); rows = []
    mode = os.environ.get("REGION_MODE", "enriched"); manual = json.loads(os.environ.get("REGIONS_JSON", "{}"))
    data = {sid: load_sample(sid, A) for sid in SAMPLES}
    for cond in conds:
        figs = []
        for sid in SAMPLES:
            D = data[sid]; f = f"{A}/{sid}_all_conditions_percell.csv.gz"; col = "label_" + cond[3:]
            if col not in pd.read_csv(f, nrows=0).columns: raise SystemExit("unknown condition " + cond)
            t = pd.read_csv(f, usecols=["cell", col]); lab = dict(zip(t.cell.map(cn), t[col]))
            types = np.array([lab.get(int(i)) for i in D["ids"]], dtype=object)
            if manual.get(sid): wins, desc = [tuple(v) for v in manual[sid]], ["manual"] * len(manual[sid])
            elif mode == "enriched": wins, desc = pick_enriched(sid, D, types)
            else: wins, desc = pick_regions(sid, D)
            for k, (w, d) in enumerate(zip(wins, desc)): print(f"[{sid}] {cond} region {k+1} centre ({w[0]:.0f}, {w[1]:.0f}) px | {d}", flush=True)
            fig = figure(sid, D, wins, cond, types, rows); figs.append(fig)
            fig.savefig(f"{out}/figures/he_mosaic/he_segmentation_mosaic_{cond}_{sid}.png", dpi=220, facecolor="white")
        with PdfPages(f"{out}/figures/he_mosaic/he_segmentation_mosaic_{cond}.pdf") as pdf:
            for fig in figs:
                fig.patch.set_visible(False); pdf.savefig(fig, dpi=300)
        print("wrote", f"{out}/figures/he_mosaic/he_segmentation_mosaic_{cond}.pdf", flush=True); plt.close("all")
    t = pd.DataFrame(rows); t.to_csv(out + "/tables/he_segmentation_mosaic_regions.csv", index=False)
    print(t[["sample", "region", "n_cells"] + ["frac_" + c for c in TYPE_COL] + ["section_frac_" + c for c in ENRICH]].round(3).to_string())

if __name__ == "__main__":
    main(*sys.argv[1:])
