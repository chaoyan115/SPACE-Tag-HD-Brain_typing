#!/usr/bin/env python3
"""Stream-download the Allen Brain Cell Atlas MERFISH-C57BL6J-638850 CCF parcellation view
(Yao et al. 2023; Zhang et al. 2023) and keep only the columns used here, gzipped (~136 MB).
The full view is 1.6 GB; we retain per-cell CCF coordinates, taxonomy and CCF region.
usage: download_merfish.py OUT.csv.gz
"""
import csv, gzip, io, os, sys, urllib.request

URL = ("https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com/"
       "metadata/MERFISH-C57BL6J-638850-CCF/20231215/views/"
       "cell_metadata_with_parcellation_annotation.csv")
if len(sys.argv) != 2:
    raise SystemExit(__doc__)
DST = sys.argv[1]
os.makedirs(os.path.dirname(os.path.abspath(DST)), exist_ok=True)

KEEP = ["cell_label", "brain_section_label", "neurotransmitter", "class", "subclass",
        "x_ccf", "y_ccf", "z_ccf",
        "parcellation_division", "parcellation_structure", "parcellation_substructure"]

req = urllib.request.Request(URL, headers={"User-Agent": "curl/8"})
n = 0
with urllib.request.urlopen(req) as resp:
    text = io.TextIOWrapper(resp, encoding="utf-8", newline="")
    r = csv.reader(text)
    header = next(r)
    idx = {c: header.index(c) for c in KEEP}
    with gzip.open(DST, "wt", newline="") as fo:
        w = csv.writer(fo)
        w.writerow(KEEP)
        for row in r:
            w.writerow([row[idx[c]] for c in KEEP])
            n += 1
            if n % 500000 == 0:
                print(f"  rows={n}", flush=True)
print(f"DONE. wrote {n} cells -> {DST}", flush=True)
