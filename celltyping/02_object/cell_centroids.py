#!/usr/bin/env python3
"""Cell centroids (full-resolution image pixels) from SpaceRanger's cell_segmentations.geojson.

Centroid = mean of the polygon's vertices; the cell id is formatted as cellid_%09d-1 so it joins to
the barcode_mappings.parquet cell_id.
usage: cell_centroids.py SPACERANGER_RUN_DIR OUT.csv   (the directory that contains outs/)

Also emits the microns-per-pixel scale from the SpaceRanger scalefactors so downstream spatial
work can convert without re-deriving it.
"""
import json, os, sys, csv

SEG = sys.argv[1]                      # …/260816_HD_K27ac_1x2_seg
OUTC = sys.argv[2]                     # tables/<sid>_centroids.csv
GEO = os.path.join(SEG, "outs", "segmented_outputs", "cell_segmentations.geojson")
SF = os.path.join(SEG, "outs", "segmented_outputs", "spatial", "scalefactors_json.json")

with open(GEO) as f:
    gj = json.load(f)
feats = gj["features"]
rows = []
for ft in feats:
    coords = ft["geometry"]["coordinates"][0]
    xs = [p[0] for p in coords]; ys = [p[1] for p in coords]
    cid = int(ft["properties"]["cell_id"])
    rows.append(("cellid_%09d-1" % cid, sum(xs) / len(xs), sum(ys) / len(ys), len(coords)))

with open(OUTC, "w", newline="") as o:
    w = csv.writer(o); w.writerow(["cell", "px", "py", "n_vertices"])
    w.writerows(rows)

print(f"cells: {len(rows)}", flush=True)
print(f"x range: {min(r[1] for r in rows):.1f} .. {max(r[1] for r in rows):.1f}")
print(f"y range: {min(r[2] for r in rows):.1f} .. {max(r[2] for r in rows):.1f}")
if os.path.exists(SF):
    sf = json.load(open(SF))
    print("scalefactors:", {k: v for k, v in sf.items() if "micron" in k or "spot" in k or "bin" in k})
