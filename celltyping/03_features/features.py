#!/usr/bin/env python3
"""Per-cell reference feature counts for one section, in one streaming pass over the cell-level fragments.

Two feature families, both counted as fragment MIDPOINTS inside merged intervals, weighted by BED column 5:

  ccre_specific  class-specific cCREs from Zu et al. 2023 (data/references/zu_ccre_specific/*_slop.bed.gz)
  abc200_body    top-200 marker genes per class from the Allen Brain Cell Atlas scRNA-seq reference
                 (Yao et al. 2023; data/references/abc_class_genes), gene body +/- 10 kb

Gene coordinates come from the Space Ranger mm10 reference GTF (Ensembl gene_id). Tables are raw counts;
normalisation (per kb, per cell nCount, z-score) happens in combine_abc.py and assign_celltypes.py.
usage: features.py SID FRAG_CELLS.bed.gz CELLS_META.csv ZU_SPEC_DIR ABC_GENES_DIR GTF OUT_TABLE_DIR
"""
import os, re, sys
import numpy as np, pandas as pd

if len(sys.argv) != 8: raise SystemExit(__doc__)
SID   = sys.argv[1]
FRAG  = sys.argv[2]      # <sid>_fragments_CELLS.bed.gz
CELLS = sys.argv[3]      # <sid>_cells_meta.csv  (cell order comes from here)
ZSPEC = sys.argv[4]      # directory of <class>_slop.bed[.gz]
ABCD  = sys.argv[5]      # directory of class_genes_<class>.txt
GTF   = sys.argv[6]
T     = sys.argv[7]      # output tables dir

CLASSES = ["Excitatory","Inhibitory","Oligo_OPC","Astro_Epen","Vascular","Immune"]
ZCLS = ["CTX_ExN","HPF_ExN","THAL_ExN","AMY_ExN","STR_PAL_GABA","InN_tel","HY_Neuron",
        "Oligo_OPC","Astro_Epen","Immune_Vascular"]
def log(m): print(m, flush=True)

def merge_iv(iv):
    """iv: list of (chrom, start, end) -> {chrom: (starts, ends)} with intervals merged."""
    d = {}
    for ch, s, e in iv: d.setdefault(ch, []).append((s, e))
    out = {}
    for ch, v in d.items():
        v.sort(); ks, ke = [v[0][0]], [v[0][1]]
        for s, e in v[1:]:
            if s <= ke[-1]: ke[-1] = max(ke[-1], e)
            else: ks.append(s); ke.append(e)
        out[ch] = (np.asarray(ks, np.int64), np.asarray(ke, np.int64))
    return out

def bed_set(path):
    if not os.path.exists(path): path += ".gz"
    b = pd.read_csv(path, sep="\t", header=None, usecols=[0,1,2],
                    names=["chrom","start","end"], dtype={0:str,1:np.int64,2:np.int64})
    return merge_iv(list(zip(b.chrom.values, b.start.values, b.end.values)))

def span_kb(d): return sum(int((e-s).sum()) for s,e in d.values())/1000.0

# ── gene coordinates ──────────────────────────────────────────────────────────────────────
byid, byname = {}, {}
with open(GTF) as fh:
    for line in fh:
        if line[0] == "#": continue
        f = line.split("\t")
        if len(f) < 9 or f[2] != "gene": continue
        gi = re.search(r'gene_id "([^".]+)', f[8]); gn = re.search(r'gene_name "([^"]+)"', f[8])
        rec = (f[0], int(f[3]), int(f[4]))
        if gi: byid.setdefault(gi.group(1), rec)
        if gn: byname.setdefault(gn.group(1), rec)
log(f"GTF: {len(byid):,} gene_ids, {len(byname):,} gene_names")

def gene_set(items):
    iv, miss = [], 0
    for key, use_id, pad in items:
        rec = (byid if use_id else byname).get(key)
        if rec is None: miss += 1; continue
        ch, s, e = rec; iv.append((ch, max(0, s-pad), e+pad))
    return merge_iv(iv), len(iv), miss

# ── assemble every interval set ───────────────────────────────────────────────────────────
SETS, KB = {}, {}
for c in ZCLS:
    SETS[("ccre_specific", c)] = bed_set(f"{ZSPEC}/{c}_slop.bed")
for tag, n_top in (("abc200_body", 200),):
    for c in CLASSES:
        ens = pd.read_csv(f"{ABCD}/class_genes_{c}.txt", sep="\t").head(n_top).ensembl
        d, n, miss = gene_set([(e, True, 10000) for e in ens])
        SETS[(tag, c)] = d; log(f"  {tag:<12} {c:<11} genes={n:>4} missing={miss:>3} {span_kb(d)/1000:7.2f} Mb")
for k, d in SETS.items(): KB[k] = span_kb(d)
log(f"interval sets: {len(SETS)}")

# ── cell index ────────────────────────────────────────────────────────────────────────────
ref = pd.read_csv(CELLS, usecols=["cell"])
idx = ref.cell.str.extract(r"cellid_(\d+)")[0].astype(np.int64).values
NC = int(idx.max()) + 1
acc = {k: np.zeros(NC) for k in SETS}
tot = np.zeros(NC)
log(f"cells: {len(ref):,}   max cell index: {NC-1}")

# ── one streaming pass ────────────────────────────────────────────────────────────────────
SETL = list(SETS.items())
n = 0
for chunk in pd.read_csv(FRAG, sep="\t", header=None, usecols=[0,1,2,3,4],
                         names=["chrom","start","end","cell","w"], chunksize=16_000_000,
                         dtype={0:str,1:np.int64,2:np.int64,3:str,4:np.float64}):
    n += len(chunk)
    lab = chunk.cell.str.slice(7, 16).astype(np.int64).values   # Space Ranger cell ids are cellid_%09d-1
    ok = lab < NC
    lab = lab[ok]; w = chunk.w.values[ok]
    mid = ((chunk.start.values + chunk.end.values) // 2)[ok]
    ch = chunk.chrom.values[ok]
    np.add.at(tot, lab, w)
    # group rows by chromosome ONCE, then reuse for every interval set
    order = np.argsort(ch, kind="stable")
    ch_s = ch[order]
    bounds = np.flatnonzero(np.r_[True, ch_s[1:] != ch_s[:-1], True])
    groups = [(ch_s[bounds[i]], order[bounds[i]:bounds[i+1]]) for i in range(len(bounds)-1)]
    for key, d in SETL:
        a = acc[key]
        for chrom, rows in groups:
            iv = d.get(chrom)
            if iv is None: continue
            s, e = iv; m = mid[rows]
            j = np.searchsorted(s, m, side="right") - 1
            g = j >= 0
            hit = np.zeros(len(m), bool); hit[g] = m[g] < e[j[g]]
            if hit.any(): np.add.at(a, lab[rows[hit]], w[rows[hit]])
    log(f"  {n:,} fragment lines")

# ── write ─────────────────────────────────────────────────────────────────────────────────
os.makedirs(T, exist_ok=True)
for tag, cols, prefix in (("ccre_specific", ZCLS, "cc_"), ("abc200_body", CLASSES, "mk_")):
    out = pd.DataFrame({"cell": ref.cell.values})
    for c in cols: out[prefix + c] = acc[(tag, c)][idx]
    out.to_csv(f"{T}/{SID}_{tag}_percell.csv", index=False)
    pd.Series({c: KB[(tag, c)] for c in cols}).to_csv(f"{T}/{SID}_{tag}_kb.csv", header=["kb"])
    med = out[[prefix + c for c in cols]].median().round(1).to_dict()
    log(f"wrote {SID}_{tag}_percell.csv   median frags/cell: {med}")

pd.DataFrame({"cell": ref.cell.values, "bed_frags": tot[idx]}).to_csv(
    f"{T}/{SID}_bedtotal_percell.csv", index=False)
log(f"GATE  total fragment lines streamed: {n:,}   median bed frags/cell: {np.median(tot[idx]):.0f}")
log("DONE")
