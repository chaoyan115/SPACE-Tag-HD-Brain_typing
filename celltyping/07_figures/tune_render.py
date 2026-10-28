#!/usr/bin/env python3
"""Render the cell-type maps (SPACE-Tag-HD vs MERFISH, five classes) and the anatomy page from a parameter JSON.
Reads only the bundles written by build_tune_bundle.py under OUTDIR/inputs; writes OUTDIR/figures/tuned/.
usage: tune_render.py PARAMS.json OUTDIR   (Fig. 3: params_final_composite.json)"""
import sys, os, json, importlib.util
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = None   # set from the command line
DEFAULT = dict(
    conditions=["af_uniform20_lambda0p25", "af_uniform20_lambda1p0", "af_distance20_lambda1p0", "af_he20_perm_lambda1p0"],
    samples=["2601", "260816"], dot_size=0.22, merfish_dot_size={"2601": 0.45, "260816": 0.22},
    score_lo=1.0 / 6, score_hi=0.80, score_limits_by_class={}, gamma_by_class={}, gamma=1.0, pale_floor=0.22, min_score=0.0,
    confident_on_top=True, alpha=1.0, show_background=False, background_color="#E8E8E8", background_size=0.10,
    show_merfish=True, merfish_section={"2601": 40, "260816": 38}, merfish_crop_ml={"2601": [3.63, 11.51], "260816": None},
    merfish_mirror={"2601": True, "260816": False}, colors={}, fig_width=12.6, row_height=2.25, title_fontsize=8,
    show_colorbar=True, show_anatomy_page=True, anatomy_style="solid", anatomy_grid_um=20, anatomy_smooth_um=40, anatomy_boundary_width=0.5, anatomy_boundary_color="#FFFFFF", anatomy_dot_size=1.6, anatomy_colors={}, pdf_dots="raster", vector_color_levels=12, font_family="DejaVu Sans", preview_dpi=170, pdf_dpi=600, write_pdf=True, include_method_page=False, output_suffix="_tuned")
# Optional figure-assembly controls: show_classes = subset/order of class columns (default all six);
# class_titles = display name per class; show_percent = add the class share to the title; row_labels = bold row name
# (key "merfish" or a condition name) printed above the small provenance line.
# anatomy_names = legend name per region code, anatomy_short = on-tissue label, anatomy_legend_order = full legend list
# (when set, every listed region gets its own swatch and the merged grey "other" entry is not used).
# anatomy_merge = {"PAL": "fiber_tracts"} relabels cells of the first region as the second before drawing (one shape, one label)
DEFAULT.update(anatomy_merge={})
DEFAULT.update(anatomy_names={}, anatomy_short={}, anatomy_legend_order=None)
DEFAULT.update(show_classes=None, class_titles={}, show_percent=True, row_labels={})
COL = {"Excitatory": "#4C78A8", "Inhibitory": "#F2A65A", "Oligo_OPC": "#54A24B", "Astro_Epen": "#9467bd", "Vascular": "#8C564B", "Immune": "#E377C2"}

# Locked palette from the brain-anatomy-palette skill (2026-09-29). Fiber tracts, ventricles and unassigned in-tissue
# cells all take the skill's "other" grey; they keep their labels on the tissue. Legend order is the skill's.
OTHER = "#8E8F92"
REGCOL = {"Isocortex": "#54A3C5", "HPF": "#90C261", "TH": "#E27471", "HY": "#EEA94C", "STR": "#5C7BBA", "PAL": "#8B8FAD",
          "CTXsp": "#9771AC", "OLF": "#BFD787", "fiber_tracts": OTHER, "VS": OTHER, "unassigned": OTHER}
LEGEND_ORDER = ["Isocortex", "HPF", "TH", "HY", "STR", "PAL", "CTXsp", "OLF"]
REGNAME = {"Isocortex": "Isocortex", "HPF": "HPF  hippocampal formation", "CTXsp": "CTXsp  cortical subplate", "OLF": "OLF  olfactory areas",
           "STR": "STR  striatum", "PAL": "PAL  pallidum", "TH": "TH  thalamus", "HY": "HY  hypothalamus", "fiber_tracts": "fiber tracts",
           "VS": "VS  ventricular systems", "unassigned": "unassigned / outside"}
REGSHORT = {"fiber_tracts": "fiber tracts"}

def merfish_xy(P, sid, M):
    sec = int(P["merfish_section"][sid]); q = M["section"] == sec; ml, dv = M["ml"][q], M["dv"][q]; crop = P["merfish_crop_ml"].get(sid); k = np.ones(len(ml), bool)
    if crop: k = (ml >= crop[0]) & (ml <= crop[1])
    ml, dv = ml[k], dv[k]
    mx = (((crop[0] + crop[1]) if crop else (ml.min() + ml.max())) - ml) if P["merfish_mirror"].get(sid) else ml
    return sec, mx, dv, np.flatnonzero(q)[k], bool(crop)

def solid_panel(ax, x, y, code, REG, rc, P, title):
    """Solid region shapes. Each grid pixel takes the region of its nearest cell; pixels with no local cell support are
    left white (outside the tissue). Region masks are Gaussian-smoothed and each region is drawn where its smoothed
    mask is the largest, as one vector shape per region, so boundaries are smooth and regions tile without gaps."""
    from scipy.spatial import cKDTree
    from scipy import ndimage as ndi
    g = P["anatomy_grid_um"] / 1000.0; sig = max(0.5, P["anatomy_smooth_um"] / P["anatomy_grid_um"])
    gx = np.arange(x.min() - 0.1, x.max() + 0.1 + g, g); gy = np.arange(y.min() - 0.1, y.max() + 0.1 + g, g); X, Y = np.meshgrid(gx, gy)
    pts = np.column_stack([X.ravel(), Y.ravel()])
    # Tissue support comes only from cells that carry an atlas label, so off-tissue debris and cells outside the atlas
    # are not drawn (brain-anatomy-palette rule: outside the tissue stays white). Unlabelled cells inside the brain
    # still colour their own pixels grey.
    inatlas = code != REG.index("unassigned")
    d3 = cKDTree(np.column_stack([x[inatlas], y[inatlas]])).query(pts, k=3)[0][:, 2]
    tissue = ndi.binary_opening(ndi.binary_closing((d3 < 0.09).reshape(X.shape), iterations=3), iterations=2)
    lab = code[cKDTree(np.column_stack([x, y])).query(pts, k=1)[1]].reshape(X.shape)
    S = np.stack([ndi.gaussian_filter(((lab == j) & tissue).astype(float), sig) for j in range(len(REG))] + [ndi.gaussian_filter((~tissue).astype(float), sig)])
    win = S.argmax(0)
    for j, r in enumerate(REG):
        if not (win == j).any(): continue
        f = S[j] - np.delete(S, j, axis=0).max(0)
        cs = ax.contourf(X, Y, f, levels=[0, 2], colors=[rc[r]], antialiased=True)
        sets = [cs]
        if P["anatomy_boundary_width"] > 0: sets.append(ax.contour(X, Y, f, levels=[0], colors=[P["anatomy_boundary_color"]], linewidths=P["anatomy_boundary_width"]))
        for q in sets:                                   # unclipped: a clipped shape opens in Illustrator as a clip group the size of the whole panel
            for coll in getattr(q, "collections", [q]):
                coll.set_clip_on(False)
    style(ax, x, y, dark=True); ax.set_title(title, fontsize=9, pad=4)
    for j, r in enumerate(REG[:-1]):                                    # label at the point deepest inside the region
        m = win == j
        if m.sum() * g * g < 0.05: continue
        d = ndi.distance_transform_edt(m); i, jj = np.unravel_index(np.argmax(d), d.shape)
        ax.text(X[i, jj], Y[i, jj], REGSHORT.get(r, r), fontsize=7.5, ha="center", va="center", fontweight="bold", color="#111111",
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.85))

def anatomy_panel(ax, x, y, code, REG, rc, size, rast, title, P=None):
    if P is not None and P["anatomy_style"] == "solid": return solid_panel(ax, x, y, code, REG, rc, P, title)
    under = [REG.index(r) for r in ("unassigned", "fiber_tracts", "VS")]
    for j in under + [q for q in range(len(REG)) if q not in under]:          # the grey classes first, underneath
        k = code == j
        if k.any(): ax.scatter(x[k], y[k], s=size, color=rc[REG[j]], linewidths=0, rasterized=rast, clip_on=rast, gid="region_" + REG[j])
    style(ax, x, y, dark=True); ax.set_title(title, fontsize=9, pad=4)
    # label each region at its densest spot (mode of a 0.25 mm grid), which stays inside the region for bilateral structures
    for j, r in enumerate(REG[:-1]):
        k = code == j
        if k.sum() < 150: continue
        H, xe, ye = np.histogram2d(x[k], y[k], bins=[np.arange(x.min(), x.max() + 0.25, 0.25), np.arange(y.min(), y.max() + 0.25, 0.25)])
        Hs = H.copy(); Hs[1:-1, 1:-1] = sum(H[1 + a:H.shape[0] - 1 + a, 1 + b:H.shape[1] - 1 + b] for a in (-1, 0, 1) for b in (-1, 0, 1))
        i, jj = np.unravel_index(np.argmax(Hs), Hs.shape)
        ax.text((xe[i] + xe[i + 1]) / 2, (ye[jj] + ye[jj + 1]) / 2, REGSHORT.get(r, r), fontsize=7.5, ha="center", va="center", fontweight="bold", color="#111111",
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=rc[r], linewidth=1.0, alpha=0.9))

def anatomy_page(P, bundles, M):
    REGNAME.update(P["anatomy_names"]); REGSHORT.update(P["anatomy_short"])
    rc = dict(REGCOL); rc.update(P["anatomy_colors"]); rast = P["pdf_dots"] != "vector"; sids = list(bundles); n = len(sids)
    fig = plt.figure(figsize=(P["fig_width"], 5.3 * n + 0.8))
    fig.suptitle("Anatomical key: Allen CCF regions in the same display frames as the cell-type maps", fontsize=10, x=0.02, y=1 - 0.2 / (5.3 * n + 0.8), ha="left", fontweight="bold")
    fig.text(0.02, 1 - 0.5 / (5.3 * n + 0.8), ("Solid shapes are drawn from the per-cell region labels (nearest cell on a {} um grid, smoothed over {} um). ".format(P["anatomy_grid_um"], P["anatomy_smooth_um"]) if P["anatomy_style"] == "solid" else "") +
             "Left: our section, CCF regions assigned through ABBA registration. Right: MERFISH control, atlas parcellation of that dataset.",
             fontsize=7.5, ha="left", va="center", color="#555555")
    top = 1 - 0.85 / (5.3 * n + 0.8); h = (top - 0.02) / n
    for r, sid in enumerate(sids):
        B = bundles[sid]; REG = [str(v) for v in B["regions"]]
        def merged(code):
            code = np.array(code, copy=True)
            for a, b in P["anatomy_merge"].items(): code[code == REG.index(a)] = REG.index(b)
            return code
        y0 = top - (r + 1) * h + 0.03 * h
        a1 = fig.add_axes([0.02, y0, 0.37, 0.9 * h]); a2 = fig.add_axes([0.40, y0, 0.37, 0.9 * h])
        anatomy_panel(a1, B["x"], B["y"], merged(B["region"]), REG, rc, P["anatomy_dot_size"], rast, "{} H3K27ac, n={:,} cells".format(sid, len(B["x"])), P)
        sec, mx, dv, idx, crop = merfish_xy(P, sid, M)
        anatomy_panel(a2, mx, dv, merged(M["region"][idx]), REG, rc, P["anatomy_dot_size"] * (1.0 if crop else 0.6), rast,
                      "MERFISH control, section .{}, n={:,} cells ({})".format(sec, len(mx), "capture window" + (", mirrored" if P["merfish_mirror"].get(sid) else "") if crop else "full section"), P)
        if r == 0:
            from matplotlib.lines import Line2D
            grey = ["fiber_tracts", "VS", "unassigned"]; hd = [Line2D([], [], marker="s" if P["anatomy_style"] == "solid" else "o", linestyle="", markersize=8, color=rc[k], label=REGNAME[k]) for k in LEGEND_ORDER]
            if P["anatomy_legend_order"]: hd = [Line2D([], [], marker="s" if P["anatomy_style"] == "solid" else "o", linestyle="", markersize=8, color=rc[k], label=REGNAME[k]) for k in P["anatomy_legend_order"]]
            elif len({rc[k] for k in grey}) == 1: hd.append(Line2D([], [], marker="s" if P["anatomy_style"] == "solid" else "o", linestyle="", markersize=8, color=rc["unassigned"], label="other  fiber tracts, ventricles (VS),\n          unassigned"))
            else: hd += [Line2D([], [], marker="s" if P["anatomy_style"] == "solid" else "o", linestyle="", markersize=8, color=rc[k], label=REGNAME[k]) for k in grey]
            fig.legend(handles=hd, loc="upper left",
                       bbox_to_anchor=(0.785, top - 0.03 * h), frameon=False, fontsize=8.5, labelspacing=0.9, handletextpad=0.4, title="CCF region", title_fontsize=9, alignment="left")
    return fig

def rgb(h): return np.array([int(h[i:i + 2], 16) for i in (1, 3, 5)]) / 255.0
def tint(h, t, floor):
    base = rgb(h); pale = 1 - (1 - base) * floor; t = np.clip(np.asarray(t, float), 0, 1)[:, None]
    return pale * (1 - t) + base * t
def style(ax, x, y, dark=False):
    ax.set_xlim(x.min() - 0.1, x.max() + 0.1); ax.set_ylim(y.max() + 0.1, y.min() - 0.1); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    # Illustrator-friendly structure: no axes background patch, and ONE frame rectangle instead of four spine paths
    from matplotlib.patches import Rectangle
    for sp in ax.spines.values(): sp.set_visible(False)
    ax.patch.set_visible(False)
    ax.add_patch(Rectangle((0, 0), 1, 1, transform=ax.transAxes, fill=False, edgecolor="#333333" if dark else "#999999",
                           linewidth=0.8 if dark else 0.5, zorder=3, clip_on=False, gid="panel_frame"))

def opaque_raster(ax):
    """Rasterise everything below the frame as ONE opaque image per panel (white rectangle + dots composited together).
    Per-artist rasterisation embeds an RGBA image with a soft mask; Illustrator and PDF viewers composite and resample
    that mask differently, so the same file looked sparser in Illustrator. An opaque image has no mask to disagree on."""
    from matplotlib.patches import Rectangle
    ax.add_patch(Rectangle((0, 0), 1, 1, transform=ax.transAxes, facecolor="white", edgecolor="none", zorder=0.2, antialiased=False))
    ax.set_rasterization_zorder(1.2)      # dots are zorder 1; the axis (and its row label) is 1.5 and must stay vector text

def page(P, sid, B, M, CL, col):
    RAST = P["pdf_dots"] != "vector"
    conds = P["conditions"]; nrow = len(conds) + (1 if P["show_merfish"] else 0)
    ALL = CL; CL = [c for c in (P["show_classes"] or ALL) if c in ALL]; ci = {c: ALL.index(c) for c in CL}
    ttl = lambda c, pct: P["class_titles"].get(c, c) + (" {:.1f}%".format(pct) if P["show_percent"] else "")
    # a custom row label replaces the default first line of the MERFISH label ("MERFISH control"), so it is not printed twice
    rowlab = lambda key, small: (P["row_labels"][key] + "\n" + (small.split("\n", 1)[1] if key == "merfish" else small)) if key in P["row_labels"] else small
    fig, axes = plt.subplots(nrow, len(CL), figsize=(P["fig_width"], P["row_height"] * nrow + 0.9), squeeze=False)
    plt.subplots_adjust(left=0.065, right=0.995, top=1 - 0.75 / (P["row_height"] * nrow + 0.9), bottom=0.035 if P["show_colorbar"] else 0.01, wspace=0.05, hspace=0.17)
    fig.suptitle("{} H3K27ac: typing conditions with the MERFISH control".format(sid), fontsize=10, x=0.02, y=0.995, ha="left", fontweight="bold")
    lim = {c: tuple(P["score_limits_by_class"].get(c, [P["score_lo"], P["score_hi"]])) for c in CL}; gam = {c: float(P["gamma_by_class"].get(c, P["gamma"])) for c in CL}
    for c in CL:
        if not lim[c][1] > lim[c][0]: raise SystemExit("score limits for {} must be [low, high] with high > low".format(c))
    same = len(set(lim.values())) == 1 and len(set(gam.values())) == 1
    scale_txt = ("dot colour = max posterior from {:.2f} (pale) to {:.2f} (full), gamma {:g}".format(lim[CL[0]][0], lim[CL[0]][1], gam[CL[0]]) if same
                 else "dot colour = max posterior, limits set per class (scale bars below): " + ", ".join("{} {:.2f}-{:.2f}".format(c.split("_")[0][:5], *lim[c]) for c in CL))
    fig.text(0.02, 1 - 0.36 / (P["row_height"] * nrow + 0.9), "Condition rows: only cells typed as the class{}; {}; dot size {:g}".format(
        " with score >= {:.2f}".format(P["min_score"]) if P["min_score"] > 0 else "", scale_txt, P["dot_size"]), fontsize=7.5, ha="left", va="center", color="#555555")
    r0 = 0; x, y = B["x"], B["y"]; fs = P["title_fontsize"]
    if P["show_merfish"]:
        sec = int(P["merfish_section"][sid]); q = M["section"] == sec; ml, dv, code = M["ml"][q], M["dv"][q], M["code"][q]
        crop = P["merfish_crop_ml"].get(sid)
        if crop:
            k = (ml >= crop[0]) & (ml <= crop[1]); ml, dv, code = ml[k], dv[k], code[k]
        mx = ((ml.min() + ml.max()) - ml) if P["merfish_mirror"].get(sid) else ml
        if crop and P["merfish_mirror"].get(sid): mx = (crop[0] + crop[1]) - ml
        n6 = int((code >= 0).sum())
        for j, c in enumerate(CL):
            ax = axes[0][j]; k = code == ci[c]
            ax.scatter(mx[k], dv[k], s=P["merfish_dot_size"][sid], c=col[c], linewidths=0, alpha=P["alpha"], zorder=1, clip_on=RAST)
            if RAST: opaque_raster(ax)
            style(ax, mx, dv, dark=True); ax.set_title(ttl(c, 100.0 * k.sum() / n6), fontsize=fs, color=col[c], pad=2)
        axes[0][0].set_ylabel(rowlab("merfish", "MERFISH control\nsection .{}, n={:,}\n{}").format(sec, n6, "capture window" + (", mirrored" if P["merfish_mirror"].get(sid) else "") if crop else "full section"), fontsize=7.5, labelpad=4, fontweight="bold")
        r0 = 1
    stats = {}
    for r, cond in enumerate(conds, start=r0):
        lab, conf = B["lab__" + cond], B["conf__" + cond].astype(float); med = float(np.nanmedian(conf)); stats[cond] = med
        for j, c in enumerate(CL):
            ax = axes[r][j]; k = lab == ci[c]; lo, hi = lim[c]
            if P["show_background"]: ax.scatter(x, y, s=P["background_size"], c=P["background_color"], linewidths=0, zorder=0.6, clip_on=RAST)
            kk = k & (conf >= P["min_score"]); cf = conf[kk]
            order = np.argsort(cf) if P["confident_on_top"] else np.arange(len(cf))
            t = np.clip((cf[order] - lo) / (hi - lo), 0, 1) ** gam[c]
            if RAST:
                ax.scatter(x[kk][order], y[kk][order], s=P["dot_size"], c=tint(col[c], t, P["pale_floor"]), linewidths=0, alpha=P["alpha"], zorder=1); opaque_raster(ax)
            else:
                # vector dots: quantise the score into a few colour levels, one object group per level (pale first, so
                # confident cells stay on top). One colour per group keeps the file small and selectable in Illustrator.
                nl = max(2, int(P["vector_color_levels"])); lev = np.minimum((t * nl).astype(int), nl - 1); xs, ys = x[kk][order], y[kk][order]
                for q in range(nl):
                    w = lev == q
                    if w.any():
                        ax.scatter(xs[w], ys[w], s=P["dot_size"], color=tuple(tint(col[c], [(q + 0.5) / nl], P["pale_floor"])[0]), linewidths=0, alpha=P["alpha"],
                                   rasterized=False, clip_on=False, gid="{}_{}_level{:02d}".format(cond, c, q))
            style(ax, x, y); ax.set_title(ttl(c, 100.0 * k.mean()), fontsize=fs, color=col[c], pad=2)
        axes[r][0].set_ylabel(rowlab(cond, "{}\nn={:,}  median score {:.2f}").format(cond, len(lab), med), fontsize=7.5, labelpad=4)
    if P["show_colorbar"]:
        g = np.linspace(0, 1, 200)
        for j, c in enumerate(CL):
            bb = axes[-1][j].get_position(); cax = fig.add_axes([bb.x0 + 0.02, 0.012, bb.width - 0.04, 0.008])
            lo, hi = lim[c]
            cax.imshow(tint(col[c], g ** gam[c], P["pale_floor"])[None, :, :], aspect="auto", extent=[lo, hi, 0, 1], clip_on=False); cax.set_yticks([]); cax.patch.set_visible(False)
            cax.set_xticks([lo, hi]); cax.set_xticklabels(["{:.2f}".format(lo), "{:.2f}".format(hi)], fontsize=6); cax.tick_params(length=2, pad=1)
            for sp in cax.spines.values(): sp.set_linewidth(0.4)
    # report the dot diameter on the tissue so the size is interpretable
    bb = axes[-1][0].get_position(); ax_in = bb.width * fig.get_size_inches()[0]; mm_per_in = (x.max() - x.min() + 0.2) / ax_in
    dia_um = 2 * np.sqrt(P["dot_size"] / np.pi) / 72.0 * mm_per_in * 1000
    return fig, stats, dia_um

def main(pj, outdir):
    global OUT
    OUT = outdir
    P = dict(DEFAULT); P.update(json.load(open(pj))); col = dict(COL); col.update(P["colors"])
    if P["pdf_dots"] not in ("raster", "vector"): raise SystemExit("pdf_dots must be 'raster' or 'vector'")
    # Type 42 = TrueType text stays live text in Illustrator (matplotlib's default Type 3 arrives as outlines/glyph shapes)
    matplotlib.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": P["font_family"], "path.simplify": False})
    figs, allstats, base = [], {}, {}
    M = dict(np.load(f"{OUT}/inputs/tune_bundle_merfish.npz", allow_pickle=False)); stem = f"{OUT}/figures/tuned/conditions_with_merfish{P['output_suffix']}"
    os.makedirs(os.path.dirname(stem), exist_ok=True)
    bundles = {}
    for sid in P["samples"]:
        B = np.load(f"{OUT}/inputs/tune_bundle_{sid}.npz", allow_pickle=False); bundles[sid] = B; CL = [str(c) for c in B["classes"]]
        miss = [c for c in P["conditions"] if "lab__" + c not in B.files]
        if miss: raise SystemExit("unknown condition(s): {}\navailable: {}".format(miss, ", ".join(str(c) for c in B["conditions"])))
        fig, stats, dia = page(P, sid, B, M, CL, col); figs.append(fig)
        for c, v in stats.items(): allstats[(sid, c)] = v
        base[sid] = float(np.nanmedian(B["conf__af_molecular_only"]))
        fig.savefig(f"{stem}_{sid}.png", dpi=P["preview_dpi"], facecolor="white")
        print("{}: dot diameter on tissue ~{:.0f} um | preview {}_{}.png".format(sid, dia, stem, sid))
    if P["show_anatomy_page"]:
        fa = anatomy_page(P, bundles, M); figs.append(fa); fa.savefig(f"{stem}_anatomy.png", dpi=P["preview_dpi"], facecolor="white")
        fa.patch.set_visible(False)
        with PdfPages(f"{stem}_anatomy.pdf") as pdf: pdf.savefig(fa, dpi=P["pdf_dpi"])
        print("anatomy", f"{stem}_anatomy.pdf")
    if P["write_pdf"]:
        with PdfPages(stem + ".pdf", metadata={"Title": "Typing conditions with the MERFISH control", "Creator": "SPACE-Tag-HD-Brain_typing/celltyping/07_figures/tune_render.py"}) as pdf:
            for f in figs:
                f.patch.set_visible(False)            # a page-sized white rectangle is the first thing a click selects in Illustrator
                pdf.savefig(f, dpi=P["pdf_dpi"])
        print("pdf ({} dots, {:.1f} MB)".format(P["pdf_dots"], os.path.getsize(stem + ".pdf") / 1e6), stem + ".pdf")
    json.dump(P, open(stem + "_params.json", "w"), indent=1)

if __name__ == "__main__":
    if len(sys.argv) != 3: raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2])
