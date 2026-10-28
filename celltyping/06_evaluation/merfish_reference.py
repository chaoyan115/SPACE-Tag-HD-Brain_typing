#!/usr/bin/env python3
"""MERFISH reference maps in the same six-panel style as the condition strips.

Rows: section .40 (nearest plane to 2601, bregma -1.43; used in the three-panel figures), then
.37, .38, .39 (the three sections pooled into comp_merfish_by_region_v2.csv, the MAE truth).
Page 1: cropped to the 2601 capture ML window (3.63-11.51 mm) and mirrored, as the condition maps are.
Page 2: full sections, native CCF orientation.
Class mapping: Glutamatergic classes -> Excitatory, GABAergic -> Inhibitory, atlas classes 30, 31, 33, 34 ->
Astro_Epen, Oligo_OPC, Vascular, Immune; other classes are excluded.
usage: merfish_reference.py MERFISH_SLIM.csv.gz OUTDIR
"""
import sys, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

CL = ["Excitatory", "Inhibitory", "Oligo_OPC", "Astro_Epen", "Vascular", "Immune"]
COL = {"Excitatory": "#4C78A8", "Inhibitory": "#F2A65A", "Oligo_OPC": "#54A24B",
       "Astro_Epen": "#9467bd", "Vascular": "#8C564B", "Immune": "#E377C2"}
SECS = [("C57BL6J-638850.40", "nearest plane to 2601"), ("C57BL6J-638850.37", "MAE truth, pooled"),
        ("C57BL6J-638850.38", "MAE truth, pooled"), ("C57BL6J-638850.39", "MAE truth, pooled")]
ML = (3.63, 11.51)

def coarse(s):
    s = s.fillna("").astype(str); out = np.full(len(s), "Other", dtype=object)
    out[(s.str.contains("Glut") & ~s.str.contains("GABA")).to_numpy()] = "Excitatory"; out[s.str.contains("GABA").to_numpy()] = "Inhibitory"
    out[s.str.startswith("30 ").to_numpy()] = "Astro_Epen"; out[s.str.startswith("31 ").to_numpy()] = "Oligo_OPC"
    out[s.str.startswith("33 ").to_numpy()] = "Vascular"; out[s.str.startswith("34 ").to_numpy()] = "Immune"; return out

def page(d, crop, title, size):
    fig, axes = plt.subplots(len(SECS), 6, figsize=(12.6, 2.25 * len(SECS) + 0.5))
    plt.subplots_adjust(left=0.05, right=0.995, top=0.94, bottom=0.01, wspace=0.05, hspace=0.16)
    fig.suptitle(title, fontsize=9, x=0.02, ha="left", fontweight="bold")
    rows = []
    for r, (sec, note) in enumerate(SECS):
        g = d[d.brain_section_label.eq(sec)]
        if crop:
            g = g[(g.z_ccf >= ML[0]) & (g.z_ccf <= ML[1])]; x = (ML[0] + ML[1]) - g.z_ccf.to_numpy()
        else:
            x = g.z_ccf.to_numpy()
        y = g.y_ccf.to_numpy(); six = g.coarse.isin(CL).to_numpy(); n6 = int(six.sum())
        for ax, c in zip(axes[r], CL):
            q = g.coarse.eq(c).to_numpy()
            ax.scatter(x[q], y[q], s=size, c=COL[c], linewidths=0, alpha=1.0, rasterized=True)
            ax.set_xlim(x.min() - 0.1, x.max() + 0.1); ax.set_ylim(y.max() + 0.1, y.min() - 0.1)
            ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
            for sp in ax.spines.values(): sp.set_color("#999999"); sp.set_linewidth(0.5)
            ax.set_title("{} {:.1f}%".format(c, 100.0 * q.sum() / n6), fontsize=8, color=COL[c], pad=2)
            rows.append(dict(view="capture_window_mirrored" if crop else "full_section", section=sec, celltype=c, n=int(q.sum()), fraction_of_six_class=q.sum() / n6, n_six_class=n6, n_all=len(g)))
        axes[r][0].set_ylabel("MERFISH .{}  n={:,}\n{}\nAP {:.2f} mm".format(sec.split(".")[-1], n6, note, g.x_ccf.median()), fontsize=7.5, labelpad=4)
    return fig, rows

def main(slim, outdir):
    os.makedirs(outdir + "/figures", exist_ok=True); os.makedirs(outdir + "/tables", exist_ok=True)
    want = {s for s, _ in SECS}; keep = []
    for q in pd.read_csv(slim, chunksize=400000, usecols=["brain_section_label", "class", "x_ccf", "y_ccf", "z_ccf"]):
        keep.append(q[q.brain_section_label.isin(want)])
    d = pd.concat(keep, ignore_index=True).dropna(subset=["y_ccf", "z_ccf"])
    if set(d.brain_section_label.unique()) != want: raise RuntimeError("missing sections: " + str(want - set(d.brain_section_label.unique())))
    d["coarse"] = coarse(d["class"])
    f1, r1 = page(d, True, "MERFISH reference (Allen C57BL6J-638850), six classes. Cropped to the 2601 capture window (ML 3.63-11.51 mm), mirrored as the condition maps", 0.45)
    f2, r2 = page(d, False, "MERFISH reference (Allen C57BL6J-638850), six classes, full sections in native CCF orientation", 0.25)
    stem = outdir + "/figures/merfish_reference_sixclass"
    with PdfPages(stem + ".pdf") as pdf:
        pdf.savefig(f1, dpi=600, facecolor="white"); pdf.savefig(f2, dpi=600, facecolor="white")
    f1.savefig(stem + "_capture_window.png", dpi=200, facecolor="white"); f2.savefig(stem + "_full_section.png", dpi=200, facecolor="white")
    t = pd.DataFrame(r1 + r2); t.to_csv(outdir + "/tables/merfish_reference_sixclass_counts.csv", index=False)
    print(t[t.view.eq("capture_window_mirrored")].pivot(index="section", columns="celltype", values="fraction_of_six_class")[CL].round(4).to_string())
    print("wrote", stem + ".pdf")

if __name__ == "__main__":
    main(*sys.argv[1:])
