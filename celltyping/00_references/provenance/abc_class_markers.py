#!/usr/bin/env python3
"""Cell-CLASS specific marker genes from the ABC / Yao-2023 mouse whole-brain taxonomy.

Companion to abc_region_markers.py, which did the same at the REGION level. Motivation:
condition E's marker stream (28_ccre2_ot.py MCLASS) is only 23 genes in total, and the three
classes whose spatial maps look like density artifacts are the three that are starved --
Astro_Epen 3 genes, Immune 2, Vascular 1.

Citation: Yao Z, van Velthoven CTJ, Kunst M, et al. "A high-resolution transcriptomic and
spatial atlas of cell types in the whole mouse brain." Nature 624:317-332 (2023).
doi:10.1038/s41586-023-06812-z.  Source: precomputed_stats.h5 (per-cluster summed
log-normalised expression), same file the region markers used.

Method, mirroring the region version:
  1. cluster mean = sum / n_cells
  2. ABC class -> descendant clusters via taxonomy CLAS -> SUBC -> SUPT -> CLUS;
     class mean = cell-weighted over those clusters
  3. ABC class -> our 6 coarse classes; coarse mean = EQUAL weight per ABC class so that
     e.g. IT-ET Glut does not dominate Excitatory
  4. marker score = LFC = coarse_mean - max(other coarse means), expressed floor >= FLOOR
  5. each gene -> argmax class; top TOPN per class by LFC

Restricted to classes that can occur in this coronal forebrain section. Midbrain/pons/
medulla/cerebellum/pineal (19-29), OEC (32) and the Dopa/Sero classes are EXCLUDED: including
hindbrain Glut would dilute the Excitatory profile with biology absent from the tissue.
"""
import csv, json, os
import numpy as np, h5py

D    = "/gpfs/commons/home/cyan/data/2_published/ABC_atlas"
OUT  = D + "/class_genes"
import os as _os
TOPN, FLOOR = int(_os.environ.get("TOPN",200)), 0.5
COARSE = {
 "Excitatory": ["01","02","03","04","13","14","15","16","17","18"],
 "Inhibitory": ["05","06","07","08","09","10","11","12"],
 "Astro_Epen": ["30"], "Oligo_OPC": ["31"], "Vascular": ["33"], "Immune": ["34"],
}
CLASSES = list(COARSE)
os.makedirs(OUT, exist_ok=True)
def log(m): print(m, flush=True)

f = h5py.File(D + "/precomputed_stats.h5", "r")
sca = lambda k: (f[k][()].decode() if isinstance(f[k][()], bytes) else f[k][()])
genes = np.array(json.loads(sca("col_names")) if isinstance(sca("col_names"), str) else sca("col_names"))
c2r   = json.loads(sca("cluster_to_row"))
tt    = json.loads(sca("taxonomy_tree"))
ncell = f["n_cells"][:]; S = f["sum"][:]
nm    = tt["name_mapper"]
def nmof(level, label):
    d = nm.get(level, {}).get(label)
    return d.get("name", label) if isinstance(d, dict) else (d if isinstance(d, str) else label)

# ABC class -> clusters
clas_clusters = {}
for cl, subs in tt["CCN20230722_CLAS"].items():
    cc = []
    for sb in subs:
        for sp in tt["CCN20230722_SUBC"].get(sb, []):
            cc += tt["CCN20230722_SUPT"].get(sp, [])
    clas_clusters[cl] = cc

num2lab = {}
for cl in clas_clusters:
    n = nmof("CCN20230722_CLAS", cl)
    num2lab[n.split()[0]] = (cl, n)

CM = []
for c in CLASSES:
    mats = []
    for num in COARSE[c]:
        if num not in num2lab: log(f"  WARNING class {num} absent"); continue
        cl, nme = num2lab[num]
        rows = [c2r[x] for x in clas_clusters[cl] if x in c2r]
        nc = ncell[rows].sum()
        if not rows or nc == 0: continue
        mats.append(S[rows].sum(axis=0)/nc)
        log(f"  {c:<11} <- {nme:<22} clusters={len(rows):>4} cells={int(nc):>9,}")
    CM.append(np.mean(mats, axis=0))
CM = np.vstack(CM)
log(f"coarse expression matrix {CM.shape}")

# ensembl -> symbol from the ABC gene table (NOT EnsDb; EnsDb hangs interactively)
sym = {}
with open(D + "/gene.csv", newline="") as fh:
    rd = csv.DictReader(fh)
    idc = next((c for c in rd.fieldnames if "identifier" in c.lower()), rd.fieldnames[0])
    syc = next((c for c in rd.fieldnames if "symbol" in c.lower()), None)
    for r in rd:
        if syc: sym[r[idc]] = r[syc]
log(f"gene.csv: {len(sym):,} symbols (id col={idc}, symbol col={syc})")

summary = {}
for i, c in enumerate(CLASSES):
    v = CM[i]; other = np.delete(CM, i, axis=0).max(axis=0)
    lfc = v - other
    keep = np.where(v >= FLOOR)[0]
    order = keep[np.argsort(-lfc[keep])][:TOPN]
    with open(f"{OUT}/class_genes_{c}.txt", "w") as o:
        o.write("ensembl\tsymbol\tlfc\tmean\n")
        for j in order:
            o.write(f"{genes[j]}\t{sym.get(genes[j],'NA')}\t{lfc[j]:.3f}\t{v[j]:.3f}\n")
    top = [sym.get(genes[j], genes[j]) for j in order[:12]]
    summary[c] = (len(order), float(lfc[order[0]]), top)
    log(f"== {c:<11} n={len(order):>3}  topLFC={lfc[order[0]]:.2f}  {', '.join(top)}")

# how the existing 23-gene panel ranks in the new lists
CUR = {"Excitatory":["Slc17a7","Slc17a6"],
       "Inhibitory":["Slc32a1","Gad1","Gad2","Ppp1r1b","Pde10a","Rgs9","Adora2a","Penk","Gpr88","Tac1","Rarb"],
       "Oligo_OPC":["Plp1","Mobp","Mog","Sox10"],"Astro_Epen":["Gfap","Aqp4","Gja1"],
       "Vascular":["Cldn5"],"Immune":["C1qa","Csf1r"]}
log("\nwhere the current 23-gene panel sits in the new ranking (rank within its class, - = not in top %d)" % TOPN)
for c in CLASSES:
    ranked = [l.split("\t")[1] for l in open(f"{OUT}/class_genes_{c}.txt").read().splitlines()[1:]]
    pos = {g: (ranked.index(g)+1 if g in ranked else None) for g in CUR[c]}
    log(f"  {c:<11} " + ", ".join(f"{g}:{p if p else '-'}" for g, p in pos.items()))
log("\nDONE -> " + OUT)
