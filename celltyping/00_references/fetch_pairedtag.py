#!/usr/bin/env python3
"""Fetch the public adult-mouse-brain Paired-Tag H3K27ac subclass pseudobulks.

The CATlas portal is the processed-data release named in Wang et al. (2026), DOI
10.64898/2026.02.07.704075. The portal exposes one RPKM-normalized bigWig per ABC subclass.
The six-class harmonization is determined from the published ABC subclass names. Dopaminergic
and serotonergic subclasses are excluded because the held-out MERFISH six-class benchmark has
no corresponding class. No query, MERFISH, CCF, or spatial information is read here.
"""
import concurrent.futures as cf
import hashlib
import os
import re
import sys
import urllib.request

PORTAL = "https://catlas.org/catlas/amb-pt"
BASE = "https://catlas.org/data/catlas/amb-pt/bigwig/"


def coarse(name):
    stem = name.split(".H3K27ac")[0]
    if "Sero" in stem or ("Dopa" in stem and "Gaba" not in stem):
        return None
    if "Glut" in stem or stem.endswith("_Ex_IMN"):
        return "Excitatory"
    if "Gaba" in stem or stem.endswith("_Inh_IMN"):
        return "Inhibitory"
    n = int(stem[:3])
    if n in (318, 319, 322, 323, 325):
        return "Astro_Epen"
    if n in (326, 327):
        return "Oligo_OPC"
    if n in (329, 330, 331, 332, 333):
        return "Vascular"
    if n in (334, 335):
        return "Immune"
    raise ValueError("unmapped Paired-Tag subclass: " + name)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main(outdir):
    os.makedirs(outdir, exist_ok=True)
    html = urllib.request.urlopen(PORTAL, timeout=60).read().decode("utf-8")
    names = sorted(set(re.findall(r'"([^"]+\.H3K27ac)":"H3K27ac"', html)))
    records = [(name, coarse(name)) for name in names]
    records = [(name, cls) for name, cls in records if cls is not None]
    if len(names) != 164 or len(records) != 162:
        raise RuntimeError("portal inventory changed: {} H3K27ac tracks, {} retained".format(
            len(names), len(records)))

    def fetch(rec):
        name, cls = rec
        url = BASE + name + ".bw"
        dest = os.path.join(outdir, name + ".bw")
        part = dest + ".part"
        if not os.path.exists(dest) or os.path.getsize(dest) == 0:
            if os.path.exists(part):
                os.unlink(part)
            urllib.request.urlretrieve(url, part)
            os.replace(part, dest)
        return name, cls, url, os.path.getsize(dest), sha256(dest)

    with cf.ThreadPoolExecutor(max_workers=8) as pool:
        got = list(pool.map(fetch, records))
    manifest = os.path.join(outdir, "pairedtag_h3k27ac_manifest.tsv")
    with open(manifest, "w") as handle:
        handle.write("subclass\tcelltype\turl\tbytes\tsha256\n")
        for row in got:
            handle.write("\t".join(map(str, row)) + "\n")
    by = {}
    for _, cls, _, size, _ in got:
        by.setdefault(cls, [0, 0])
        by[cls][0] += 1
        by[cls][1] += size
    print("portal tracks: {}; retained: {}; downloaded: {:.3f} GB".format(
        len(names), len(got), sum(x[3] for x in got) / 1e9))
    for cls in sorted(by):
        print("  {:<11} {:>3} subclasses  {:>7.1f} MB".format(cls, by[cls][0], by[cls][1] / 1e6))
    print("wrote", manifest)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: fetch_pairedtag.py OUTDIR")
    main(sys.argv[1])
