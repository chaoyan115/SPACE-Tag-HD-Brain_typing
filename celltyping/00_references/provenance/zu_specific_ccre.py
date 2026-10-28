#!/usr/bin/env python3
# R2-A part1: build MORE-SPECIFIC coarse-class cCRE sets from the 10 coarse union
# BEDs. A cCRE shared by many classes carries no cell-type signal (it inflates the
# per-class FRiP baseline ~= its set-size fraction). Keep, per class, only cCREs
# present in <= K coarse classes -> stronger raw contrast before normalization.
import os, glob, collections

SRC = "/gpfs/commons/home/cyan/data/2_published/Zu_2023/coarse_cCREs"
OUT = "/gpfs/commons/home/cyan/data/2_published/Zu_2023/coarse_cCREs_specific"
os.makedirs(OUT, exist_ok=True)
K = int(os.environ.get("KSPEC", "2"))   # keep cCREs used by <= K classes

beds = sorted(glob.glob(os.path.join(SRC, "*_cCRE.bed")))
classes = [os.path.basename(b).replace("_cCRE.bed", "") for b in beds]
print(f"K={K}; {len(classes)} classes:", classes, flush=True)

# per-cCRE -> list of classes containing it
memb = collections.defaultdict(list)
percls = {}
for b, cl in zip(beds, classes):
    s = set()
    with open(b) as f:
        for line in f:
            p = line.split("\t")[:3]
            key = (p[0], p[1], p[2].strip())
            s.add(key)
    percls[cl] = s
    for key in s:
        memb[key].append(cl)
print("total distinct cCREs across classes:", len(memb), flush=True)

# membership-count distribution
dist = collections.Counter(len(v) for v in memb.values())
print("membership-count distribution (n_classes: n_cCRE):",
      {k: dist[k] for k in sorted(dist)}, flush=True)

# per class, keep cCREs with membership <= K
rows = []
for cl in classes:
    keep = [key for key in percls[cl] if len(memb[key]) <= K]
    keep.sort(key=lambda x: (x[0], int(x[1])))
    fn = os.path.join(OUT, cl + "_cCRE.bed")
    with open(fn, "w") as o:
        for chrom, s, e in keep:
            o.write(f"{chrom}\t{s}\t{e}\t{cl}\n")
    rows.append((cl, len(percls[cl]), len(keep)))
    print(f"  {cl}: {len(percls[cl])} -> {len(keep)} specific cCREs", flush=True)

with open(os.path.join(OUT, "coarse_classes.txt"), "w") as o:
    for cl, _, n in rows:
        o.write(f"{cl}\t{n}\n")
with open(os.path.join(OUT, "specificity_summary.tsv"), "w") as o:
    o.write("class\tn_union\tn_specific\n")
    for r in rows:
        o.write("\t".join(map(str, r)) + "\n")
print("DONE. specific BEDs in", OUT, flush=True)
