#!/usr/bin/env python3
"""Assign every segmented cell an Allen CCFv3 region from a manual ABBA/BigWarp registration.

The H&E image of each section was registered to the Allen Mouse Brain atlas (25 um) in Fiji with
ABBA and BigWarp. ABBA exports a (3, H, W) float image holding, for every pixel of the registered
image, the atlas coordinate (AP, DV, ML) in mm. That export is the input here; the registration
itself is a manual step and is not re-run.

Cell centroid (full-resolution px)  ->  pixel of the registered image  ->  atlas voxel  ->  region.

  scale = HIRES_SCALEF * (W_coords / HIRES_W)        full-res px -> coords px
  orient = flipud : the registered image was vertically flipped relative to the Space Ranger image
           (2601), so  cx = round(px*scale), cy = (H-1) - round(py*scale)
  orient = rot180 : the registered image was the Space Ranger hires image rotated 180 deg (260816),
           so the centroid is rotated first, px' = (Wh-1)/sf_h - px, py' = (Hh-1)/sf_h - py, with
           (Wh, Hh) the hires image size and sf_h its tissue_hires_scalef, then cx = rint(px'*scale)

The export channel order differs between files; AP is identified as the near-constant channel of a
coronal section and DV/ML by the image axis they vary along.

Region = deepest ancestor of the atlas structure among the coarse divisions below; fiber tracts (1009)
and the ventricular system (73) get their own labels.
usage: cells_to_ccf.py COORDS.tif CELLS.csv HIRES_IMAGE.png SCALEFACTORS.json ORIENT HIRES_SCALEF ATLAS_DIR OUT.csv
       CELLS.csv needs columns cell, px, py (full-resolution pixels)
"""
import os, sys, json
import numpy as np, pandas as pd, tifffile
from PIL import Image
Image.MAX_IMAGE_PIXELS = None

RES = 0.025          # atlas voxel, mm
HIRES_W = 6000.0     # width of the Space Ranger hires image the registration image was made from
BREGMA_AP = 5.345    # CCF AP (mm) of bregma, as used for the bregma column
COARSE = {315: "Isocortex", 1089: "HPF", 549: "TH", 1097: "HY", 703: "CTXsp", 477: "STR",
          803: "PAL", 313: "MB", 1065: "HB", 512: "CB", 698: "OLF", 1009: "fiber_tracts", 73: "VS"}


def channel_order(co):
    val = np.isfinite(co).all(0)
    spread = [float(np.subtract(*np.percentile(co[i][val], [95, 5]))) for i in range(3)]
    iap = int(np.argmin(spread))
    rest = [i for i in range(3) if i != iap]
    grad = {i: (abs(np.nanmean(np.diff(np.where(val, co[i], np.nan), axis=0))),
                abs(np.nanmean(np.diff(np.where(val, co[i], np.nan), axis=1)))) for i in rest}
    idv = max(rest, key=lambda i: grad[i][0] - grad[i][1])
    iml = [i for i in rest if i != idv][0]
    print("channel order: AP=ch{} DV=ch{} ML=ch{}".format(iap, idv, iml), flush=True)
    return [iap, idv, iml]


def main(coords, cells, hires_png, scalefactors, orient, hires_scalef, atlas, out):
    hires_scalef = float(hires_scalef)
    ann = tifffile.imread(os.path.join(atlas, "annotation.tiff"))
    paths, acr = {0: []}, {0: "bg"}
    for s in json.load(open(os.path.join(atlas, "structures.json"))):
        paths[int(s["id"])] = [int(x) for x in s.get("structure_id_path", [])]
        acr[int(s["id"])] = s.get("acronym", str(s["id"]))

    def coarse(i):
        for a in reversed(paths.get(int(i), [])):
            if a in COARSE: return COARSE[a]
        return "other" if i else "bg"

    co = tifffile.imread(coords).astype(np.float64)
    if co.ndim == 3 and co.shape[0] != 3 and co.shape[-1] == 3:
        co = np.moveaxis(co, -1, 0)
    co = co[channel_order(co)]
    _, H, W = co.shape
    scale = hires_scalef * (W / HIRES_W)

    d = pd.read_csv(cells, usecols=["cell", "px", "py"])
    px, py = d.px.to_numpy(float), d.py.to_numpy(float)
    if orient == "flipud":
        cx = np.round(px * scale).astype(int); cy = (H - 1) - np.round(py * scale).astype(int)
    elif orient == "rot180":
        wh, hh = Image.open(hires_png).size
        sf_h = float(json.load(open(scalefactors))["tissue_hires_scalef"])
        d["px_rot180"] = (wh - 1) / sf_h - px; d["py_rot180"] = (hh - 1) / sf_h - py
        cx = np.rint(d.px_rot180.to_numpy() * scale).astype(int); cy = np.rint(d.py_rot180.to_numpy() * scale).astype(int)
    else:
        raise SystemExit("ORIENT must be flipud or rot180")

    inb = (cx >= 0) & (cx < W) & (cy >= 0) & (cy < H)
    ap = np.full(len(d), np.nan); dv = np.full(len(d), np.nan); ml = np.full(len(d), np.nan)
    ap[inb] = co[0, cy[inb], cx[inb]]; dv[inb] = co[1, cy[inb], cx[inb]]; ml[inb] = co[2, cy[inb], cx[inb]]
    with np.errstate(invalid="ignore"):
        ai, di, mi = np.rint(ap / RES), np.rint(dv / RES), np.rint(ml / RES)
    ok = inb & np.isfinite(ap) & (ai >= 0) & (ai < ann.shape[0]) & (di >= 0) & (di < ann.shape[1]) \
        & (mi >= 0) & (mi < ann.shape[2])
    sid = np.zeros(len(d), int)
    sid[ok] = ann[ai[ok].astype(int), di[ok].astype(int), mi[ok].astype(int)]
    d["ccf_id"] = sid
    d["ccf_acronym"] = [acr.get(int(v), "bg") for v in sid]
    d["ccf_region"] = np.where(ok, [coarse(v) for v in sid], "outside")
    d["AP_mm"] = ap; d["bregma_mm"] = BREGMA_AP - ap
    d.to_csv(out, index=False)
    apm = float(np.nanmedian(ap[ok]))
    print("cells {:,}  in atlas {:,}  median AP {:.3f} mm = bregma {:+.3f} mm".format(len(d), int(ok.sum()), apm, BREGMA_AP - apm))
    print(d.ccf_region.value_counts().to_string())
    print("wrote", out)


if __name__ == "__main__":
    if len(sys.argv) != 9:
        raise SystemExit(__doc__)
    main(*sys.argv[1:])
