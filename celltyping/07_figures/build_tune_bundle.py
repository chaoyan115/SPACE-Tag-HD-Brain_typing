#!/usr/bin/env python3
"""Compact plotting bundles for the cell-type maps and the MERFISH comparison.

Writes OUTDIR/inputs/tune_bundle_{2601,260816}.npz (display-frame x, y in mm; CCF region code; label code
and max posterior from assign_celltypes.py, stored under the name af_distance20_lambda1p0) and
OUTDIR/inputs/tune_bundle_merfish.npz (MERFISH sections .37-.40, six-class code, CCF division).
usage: build_tune_bundle.py TABLE_DIR MERFISH_SLIM.csv.gz OUTDIR
       TABLE_DIR holds {sid}_celltypes_percell.csv.gz, {sid}_cells_meta.csv and {sid}_cells_ccf.csv
"""
import sys, os, importlib.util
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
def load(name, fn):
    sp = importlib.util.spec_from_file_location(name, fn); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
R = load("common", os.path.join(HERE, "common.py")); MF = load("merf", os.path.join(HERE, "..", "06_evaluation", "merfish_reference.py"))
CL = R.CL
COND = "distance20_lambda1p0"   # 20 nearest cells, distance-weighted, lambda 1.0 (assign_celltypes.py)
REG = ["Isocortex", "HPF", "CTXsp", "OLF", "STR", "PAL", "TH", "HY", "fiber_tracts", "VS", "unassigned"]
MER2REG = {"lfbs": "fiber_tracts", "mfbs": "fiber_tracts", "scwm": "fiber_tracts", "cm": "fiber_tracts", "eps": "fiber_tracts",
           "fiber tracts-unassigned": "fiber_tracts", "VL": "VS", "V3": "VS", "V4": "VS", "AQ": "VS", "c": "VS"}
def regcode(v):
    v = v.where(v.isin(REG[:-1]), "unassigned"); return pd.Categorical(v, categories=REG).codes.astype("int8")
def main(T, slim, out):
    os.makedirs(out + "/inputs", exist_ok=True)
    for sid in ("2601", "260816"):
        f = f"{T}/{sid}_celltypes_percell.csv.gz"
        ccf = pd.read_csv(f"{T}/{sid}_cells_ccf.csv")
        if sid == "2601":
            co = pd.read_csv(f"{T}/{sid}_cells_meta.csv", usecols=["cell", "px", "py"])
        else:
            co = ccf[["cell", "px_rot180", "py_rot180"]]
        conds = [COND]
        d = pd.read_csv(f, usecols=["cell", "celltype", "confidence"]).rename(columns={"celltype": "label_" + COND, "confidence": "confidence_" + COND}).merge(co, on="cell", how="inner")
        x, y = (R.frame_2601(d.px.to_numpy(float), d.py.to_numpy(float)) if sid == "2601" else R.frame_260816(d.px_rot180.to_numpy(float), d.py_rot180.to_numpy(float)))
        rr = d[["cell"]].merge(ccf[["cell", "ccf_region"]].drop_duplicates("cell"), on="cell", how="left")["ccf_region"]
        print(sid, "cells without a region row:", int(rr.isna().sum()))
        arr = dict(region=regcode(rr), regions=np.array(REG), x=x.astype(np.float32), y=y.astype(np.float32), conditions=np.array(["af_" + c for c in conds]), classes=np.array(CL))
        for c in conds:
            code = pd.Categorical(d["label_" + c], categories=CL).codes.astype(np.int8)
            if (code < 0).any(): raise RuntimeError(f"{sid} {c}: label outside the six classes")
            arr["lab__af_" + c] = code; arr["conf__af_" + c] = d["confidence_" + c].to_numpy(np.float32)
        np.savez_compressed(f"{out}/inputs/tune_bundle_{sid}.npz", **arr); print(sid, len(d), "cells")
    want = {"C57BL6J-638850.%d" % k for k in (37, 38, 39, 40)}; keep = []
    for q in pd.read_csv(slim, chunksize=400000, usecols=["brain_section_label", "class", "x_ccf", "y_ccf", "z_ccf", "parcellation_division"]):
        keep.append(q[q.brain_section_label.isin(want)])
    mf = pd.concat(keep, ignore_index=True).dropna(subset=["y_ccf", "z_ccf"]); co = pd.Categorical(MF.coarse(mf["class"]), categories=CL).codes.astype(np.int8)
    np.savez_compressed(f"{out}/inputs/tune_bundle_merfish.npz", section=mf.brain_section_label.str.split(".").str[-1].astype(np.int16).to_numpy(),
                        region=regcode(mf.parcellation_division.replace(MER2REG)), regions=np.array(REG), ml=mf.z_ccf.to_numpy(np.float32), dv=mf.y_ccf.to_numpy(np.float32), code=co, classes=np.array(CL))
    print("merfish", len(mf), "cells")
if __name__ == "__main__":
    if len(sys.argv) != 4: raise SystemExit(__doc__)
    main(*sys.argv[1:])
