#!/usr/bin/env python3
"""Translate 2 um spatial barcodes to a requested Space Ranger bin or segmented cell ID."""
import argparse
import gzip
import io
import sys
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fragments", required=True)
    ap.add_argument("--mapping", required=True)
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--bin-column")
    group.add_argument("--cells", action="store_true")
    a = ap.parse_args()

    if a.cells:
        m = pd.read_parquet(a.mapping, columns=["square_002um", "cell_id", "in_cell"])
        m = m[m["in_cell"] == True].dropna(subset=["cell_id"])
        target = "cell_id"
    else:
        target = a.bin_column
        m = pd.read_parquet(a.mapping, columns=["square_002um", target]).dropna(subset=[target])
    translate = dict(zip(m["square_002um"], m[target]))

    out = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", write_through=True)
    with gzip.open(a.fragments, "rt") as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 4:
                continue
            new_barcode = translate.get(fields[3])
            if new_barcode:
                fields[3] = str(new_barcode)
                out.write("\t".join(fields) + "\n")


if __name__ == "__main__":
    main()
