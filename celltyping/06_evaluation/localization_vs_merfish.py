#!/usr/bin/env python3
"""Regional localization of HD cell types versus MERFISH.

For dataset D, class c, region r with counts n_cr:
    enrichment E_cr = (n_cr / n_r) / (n_c / n)        share of c in region r over its share in the section
    log2 E_cr with a pseudocount of 0.5 cells on every count
    composition  P_cr = n_cr / n_r                    (what the regional MAE compares)
Agreement per class = Pearson and Spearman correlation of log2 E across regions, HD versus MERFISH.
Regions: Isocortex, HPF, CTXsp, OLF, STR, TH, HY, fiber tracts, ventricles (PAL excluded: 10 cells in 2601).
MERFISH: Allen C57BL6J-638850 sections .37-.39 pooled. Inputs: OUTDIR/inputs bundles from build_tune_bundle.py.
usage: localization_vs_merfish.py OUTDIR COND [COND ...]   (Fig. 3: af_distance20_lambda1p0)
"""
import sys, os
import numpy as np, pandas as pd
from scipy.stats import pearsonr, spearmanr
SCATTER_CORR = "spearman"
SYM = {"spearman": "\u03c1", "pearson": "r"}[SCATTER_CORR]     # correlation printed on the scatter: "spearman" (rho) or "pearson" (r); the table keeps both
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
matplotlib.rcParams.update({"pdf.fonttype": 42, "font.family": "DejaVu Sans"})
B = None   # OUTDIR/inputs, set in main
REGS = ["Isocortex", "HPF", "CTXsp", "OLF", "STR", "TH", "HY", "fiber_tracts", "VS"]
RLAB = {"fiber_tracts": "fiber tracts", "VS": "ventricles"}
COL = {"Excitatory": "#3b6fb6", "Inhibitory": "#e08a2b", "Oligo_OPC": "#2ca02c", "Astro_Epen": "#9467bd", "Vascular": "#8c564b", "Immune": "#e377c2"}

def counts(lab, reg, CL, RG):
    m = np.zeros((len(CL), len(REGS)))
    for j, r in enumerate(REGS):
        k = reg == RG.index(r)
        m[:, j] = np.bincount(lab[k], minlength=len(CL))[:len(CL)]
    return m
def metrics(n):
    n = n + 0.5
    E = (n / n.sum(0, keepdims=True)) / (n.sum(1, keepdims=True) / n.sum())
    return np.log2(E), n / n.sum(0, keepdims=True)

def main(out, *conds):
    global B
    B = os.path.join(out, "inputs")
    os.makedirs(out + "/figures", exist_ok=True); os.makedirs(out + "/tables", exist_ok=True)
    M = np.load(f"{B}/tune_bundle_merfish.npz", allow_pickle=False); CL = [str(c) for c in M["classes"]]; RG = [str(r) for r in M["regions"]]
    q = np.isin(M["section"], [37, 38, 39]) & (M["code"] >= 0)
    nm = counts(M["code"][q], M["region"][q], CL, RG); Em, Pm = metrics(nm)
    rows, figs = [], []
    for sid in ("2601", "260816"):
        Bd = np.load(f"{B}/tune_bundle_{sid}.npz", allow_pickle=False); RGd = [str(r) for r in Bd["regions"]]
        for cond in conds:
            nh = counts(Bd["lab__" + cond], Bd["region"], CL, RGd); Eh, Ph = metrics(nh)
            for i, c in enumerate(CL):
                pr = pearsonr(Eh[i], Em[i])[0]; sr = spearmanr(Eh[i], Em[i])[0]
                rows.append(dict(sample=sid, condition=cond, celltype=c, pearson_log2_enrichment=pr, spearman_log2_enrichment=sr,
                                 composition_mae=float(np.abs(Ph[i] - Pm[i]).mean()), hd_cells_in_regions=int(nh[i].sum())))
            five = [i for i, c in enumerate(CL) if c != "Immune"]
            rows.append(dict(sample=sid, condition=cond, celltype="ALL five (pooled points)",
                             pearson_log2_enrichment=pearsonr(Eh[five].ravel(), Em[five].ravel())[0],
                             spearman_log2_enrichment=spearmanr(Eh[five].ravel(), Em[five].ravel())[0],
                             composition_mae=float(np.abs(Ph[five] - Pm[five]).mean()), hd_cells_in_regions=int(nh[five].sum())))
            if cond != conds[-1]: continue
            fig = plt.figure(figsize=(14.5, 4.3)); gs = fig.add_gridspec(1, 5, width_ratios=[1, 1, 0.06, 0.32, 1.05], wspace=0.3)
            lim = 2.5; names = [RLAB.get(r, r) for r in REGS]
            for k, (E, title) in enumerate(((Eh, f"SPACE-Tag-HD {sid}\n{cond}"), (Em, "MERFISH\nAllen C57BL6J-638850, sections 37 to 39"))):
                ax = fig.add_subplot(gs[0, k]); im = ax.imshow(E[five], cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
                ax.set_xticks(range(len(REGS))); ax.set_xticklabels(names, rotation=50, ha="right", fontsize=8)
                ax.set_yticks(range(len(five))); ax.set_yticklabels([CL[i] for i in five] if k == 0 else [], fontsize=8.5)
                ax.set_title(title, fontsize=9)
            cb = fig.colorbar(im, cax=fig.add_subplot(gs[0, 2])); cb.set_label("log2 enrichment\n(share in region / share in section)", fontsize=8)
            ax = fig.add_subplot(gs[0, 4])
            for i in five:
                r = [x for x in rows if x["sample"] == sid and x["condition"] == cond and x["celltype"] == CL[i]][0][SCATTER_CORR + "_log2_enrichment"]
                ax.scatter(Em[i], Eh[i], s=26, color=COL[CL[i]], label=f"{CL[i]}  {SYM} = {r:.2f}", edgecolors="white", linewidths=0.4)
            allr = rows[-1][SCATTER_CORR + "_log2_enrichment"]
            v = max(abs(Em[five]).max(), abs(Eh[five]).max()) * 1.08
            ax.plot([-v, v], [-v, v], color="#999999", lw=0.6, ls="--"); ax.axhline(0, color="#dddddd", lw=0.5); ax.axvline(0, color="#dddddd", lw=0.5)
            ax.set_xlim(-v, v); ax.set_ylim(-v, v); ax.set_aspect("equal")
            ax.set_xlabel("MERFISH log2 enrichment", fontsize=8.5); ax.set_ylabel("SPACE-Tag-HD log2 enrichment", fontsize=8.5)
            ax.set_title(f"one point per class and region; all points {SYM} = {allr:.2f} ({SCATTER_CORR.capitalize()})", fontsize=8.5)
            ax.legend(fontsize=7, frameon=False, loc="upper left", handletextpad=0.2)
            fig.patch.set_visible(False); figs.append(fig)
    t = pd.DataFrame(rows); t.to_csv(out + "/tables/localization_vs_merfish.csv", index=False)
    from matplotlib.backends.backend_pdf import PdfPages
    with PdfPages(out + "/figures/localization_vs_merfish.pdf") as pdf:
        for f in figs: pdf.savefig(f, bbox_inches="tight")
    for k, f in enumerate(figs): f.patch.set_visible(True); f.savefig(out + f"/figures/localization_vs_merfish_{('2601','260816')[k]}.png", dpi=170, bbox_inches="tight", facecolor="white")
    pd.set_option("display.width", 200)
    print(t.round(3).to_string(index=False))
    print("\nMERFISH log2 enrichment (rows = classes):"); print(pd.DataFrame(Em, index=CL, columns=REGS).round(2).to_string())

if __name__ == "__main__":
    main(*sys.argv[1:])
