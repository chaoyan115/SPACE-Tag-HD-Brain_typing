#!/usr/bin/env python3
"""Export the inputs of notebooks/fig1_hijk*.ipynb (manuscript Fig. 1h-k) into data/fig1/.

Fig. 1h-k show section 260816. Two label sets are exported:
  * no TAG: the labels of the current code (all three scores log-transformed, commit 2f542b4), as in the manuscript,
    used by notebooks/fig1_hijk.ipynb; also writes the label-independent files (MERFISH table, H&E overview, Fig. 1i
    MERFISH window);
  * TAG=earlierlabels: the labels of an earlier version in which only the Paired-Tag score was log-transformed
    (commit 695136c), used by notebooks/fig1_hijk_earlier_labels.ipynb; writes only the label-dependent files, with the
    suffix _earlierlabels.
This script is provenance: it was run once on the original outputs, and the notebooks read only what it wrote.

usage: export_fig1_inputs.py OUTDIR SR_OUTS_260816 REPO [TAG]
       OUTDIR  = output folder of run_all.sh at the commit above (tables/, inputs/)
       SR_OUTS = Space Ranger outs/ of the 260816 run with the nucleus mask
"""
import sys, os, json, hashlib, importlib.util
import numpy as np, pandas as pd
from PIL import Image

out_dir, sr_outs, repo = sys.argv[1:4]; TAG = sys.argv[4] if len(sys.argv) > 4 else ""; SFX = "_" + TAG if TAG else ""
dst = os.path.join(repo, "data", "fig1"); os.makedirs(dst, exist_ok=True)
sp = importlib.util.spec_from_file_location("mosaic", os.path.join(repo, "celltyping/07_figures/he_segmentation_mosaic.py"))
MO = importlib.util.module_from_spec(sp); sp.loader.exec_module(MO)
SID, COND = "260816", "af_distance20_lambda1p0"

# 1. cells of 260816: display-frame position (mm), CCF region, label and confidence (from the plotting bundle)
B = np.load(f"{out_dir}/inputs/tune_bundle_{SID}.npz")
CL, REG = [str(c) for c in B["classes"]], [str(r) for r in B["regions"]]
cells = pd.DataFrame(dict(x_mm=B["x"].round(5), y_mm=B["y"].round(5), region=np.array(REG)[B["region"]],
                          celltype=np.array(CL)[B["lab__" + COND]], confidence=B["conf__" + COND].round(5)))
cells.to_csv(f"{dst}/cells_260816{SFX}.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})

# 2. MERFISH C57BL6J-638850 sections 37-39 (38 is the map in Fig. 1i; 37-39 pooled for Fig. 1j-k); label-independent
if not TAG:
  M = np.load(f"{out_dir}/inputs/tune_bundle_merfish.npz"); q = np.isin(M["section"], [37, 38, 39])
  mer = pd.DataFrame(dict(section=M["section"][q], ml_mm=M["ml"][q].round(5), dv_mm=M["dv"][q].round(5),
                          celltype=np.array([str(c) for c in M["classes"]])[M["code"][q]],
                          region=np.array([str(r) for r in M["regions"]])[M["region"][q]]))
  mer.to_csv(f"{dst}/merfish_638850_s37_39.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})

  # 2b. MERFISH map window of Fig. 1i: the mediolateral CCF extent of the SPACE-Tag-HD cells that fall inside the atlas
  #     (same rule as the 2601 map: MERFISH section 40 from ML 3.63 mm, the smallest ML of the 2601 cells). CCF
  #     coordinates per cell come from the ABBA export in data/registration, read as in cells_to_ccf.py.
  import gzip, io, tifffile
  sp2 = importlib.util.spec_from_file_location("c2c", os.path.join(repo, "celltyping/05_registration/cells_to_ccf.py"))
  C2 = importlib.util.module_from_spec(sp2); sp2.loader.exec_module(C2)
  co = tifffile.imread(io.BytesIO(gzip.open(os.path.join(repo, f"data/registration/{SID}_ccf_coords.tif.gz")).read())).astype(float)
  if co.ndim == 3 and co.shape[0] != 3 and co.shape[-1] == 3: co = np.moveaxis(co, -1, 0)
  co = co[C2.channel_order(co)]; _, Hc, Wc = co.shape; scale = 0.2170139 * (Wc / C2.HIRES_W)       # REG_SCALEF_260816
  cc = pd.read_csv(f"{out_dir}/tables/{SID}_cells_ccf.csv"); cc = cc[~cc.ccf_region.isin(["outside", "bg"])]
  cx, cy = np.rint(cc.px_rot180 * scale).astype(int), np.rint(cc.py_rot180 * scale).astype(int)
  ok = (cx >= 0) & (cx < Wc) & (cy >= 0) & (cy < Hc); ml = co[2, cy[ok], cx[ok]]; ml = ml[np.isfinite(ml)]
  mapwin = dict(merfish_section=38, ml_min_mm=round(float(ml.min()), 3), ml_max_mm=round(float(ml.max()), 3), mirrored=False,
                hd_cells_used=int(len(ml)), rule="MERFISH cells with CCF ML within the ML range of the in-atlas SPACE-Tag-HD 260816 cells")
  json.dump(mapwin, open(f"{dst}/fig1i_merfish_window.json", "w"), indent=1)

# 3. H&E overview and the two zoom windows of Fig. 1h, with the clipped cell polygons and their labels
MO.SAMPLES[SID]["outs"] = sr_outs.rstrip("/")
D = MO.load_sample(SID, f"{out_dir}/tables")
lab = pd.read_csv(f"{out_dir}/tables/{SID}_celltypes_percell.csv.gz", usecols=["cell", "celltype"])
lab = dict(zip(lab.cell.map(MO.cn), lab.celltype)); types = np.array([lab.get(int(i)) for i in D["ids"]], dtype=object)
win = pd.read_csv(f"{out_dir}/tables/he_segmentation_mosaic_regions.csv", dtype={"sample": str}).query("sample == @SID and condition == @COND").sort_values("region")
img, shs, cents, H = D["img"], D["shs"], D["cents"], MO.HALF
marg = 0.03 * (cents[:, 0].max() - cents[:, 0].min())
bx0, bx1, by0, by1 = cents[:, 0].min() - marg, cents[:, 0].max() + marg, cents[:, 1].min() - marg, cents[:, 1].max() + marg
c0, c1, r0, r1 = [int(max(0, v * shs)) for v in (bx0, bx1, by0, by1)]
if not TAG:
    ov = Image.fromarray(img[r0:r1, c0:c1]); ov.thumbnail((1500, 1500), Image.LANCZOS); ov.save(f"{dst}/he_overview.jpg", quality=92)
meta = dict(section=SID, condition=COND, labels="earlier (commit 695136c)" if TAG else "current (commit 2f542b4)", microns_per_fullres_px=D["mpp"], overview_extent_px=[c0 / shs, c1 / shs, r1 / shs, r0 / shs],
            window_half_px=H, windows=[])
for _, w in win.iterrows():
    k, cx, cy = int(w.region), float(w.cx), float(w.cy); x0, x1, y0, y1 = cx - H, cx + H, cy - H, cy + H
    crop = img[max(0, int(round(y0 * shs))):int(round(y1 * shs)), max(0, int(round(x0 * shs))):int(round(x1 * shs))]
    Image.fromarray(crop).save(f"{dst}/he_window{k}{SFX}.png")
    near = np.where((cents[:, 0] > x0 - 150) & (cents[:, 0] < x1 + 150) & (cents[:, 1] > y0 - 150) & (cents[:, 1] < y1 + 150))[0]
    P, src = MO.clip_polys(D["polys"], near, x0, x1, y0, y1)
    inside = (cents[:, 0] >= x0) & (cents[:, 0] <= x1) & (cents[:, 1] >= y0) & (cents[:, 1] <= y1)
    json.dump(dict(polygons=[np.round(p, 1).tolist() for p in P], celltype=[types[t] for t in src],
                   centroid_inside=[bool(inside[t]) for t in src]), open(f"{dst}/window{k}_cells{SFX}.json", "w"))
    meta["windows"].append(dict(region=k, cx_px=cx, cy_px=cy, n_cells=int(inside.sum())))
json.dump(meta, open(f"{dst}/fig1h_meta{SFX}.json", "w"), indent=1)

with open(f"{dst}/MANIFEST.md5", "w") as fh:
    for f in sorted(os.listdir(dst)):
        if f != "MANIFEST.md5": fh.write(hashlib.md5(open(f"{dst}/{f}", "rb").read()).hexdigest() + "  " + f + "\n")
print(open(f"{dst}/MANIFEST.md5").read()); print(meta["windows"]); print(len(cells), "cells")
