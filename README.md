# SPACE-Tag-HD brain cell typing

Code for cell segmentation-based, reference-guided cell typing of SPACE-Tag-HD H3K27ac data from
coronal mouse brain sections, and for its comparison with the Allen Brain Cell Atlas
MERFISH reference (manuscript Fig. 2 and the Methods sections "Single-cell chromatin profiles",
"Cell-type reference features", "Cell-type assignment", "MERFISH reference" and "Regional comparison
with MERFISH").

The processing from FASTQ to 2-µm fragment files and the Space Ranger run are in
[SPACETag_HD-pipeline](https://github.com/chaoyan115/SPACETag_HD-pipeline). This repository makes the
nucleus mask that the pipeline takes as input, and continues from the pipeline outputs.

## 1. What this repository does

Starting from SPACE-Tag-HD data of a mouse brain section (here H3K27ac), it

1. segments nuclei on the H&E image (`segmentation/`). The mask and the image it was made on are the
   inputs of [SPACETag_HD-pipeline](https://github.com/chaoyan115/SPACETag_HD-pipeline), which runs Space
   Ranger and expands every nucleus into a cell;
2. turns the pipeline outputs into per-cell chromatin profiles: a cell-level fragment file and a Signac
   (Seurat) object of 5-kb bins per cell (steps 02 and 03);
3. assigns each cell to a class with three references (Paired-Tag H3K27ac signatures, Allen Brain Cell
   Atlas marker genes and Zu et al. class-specific cCREs), and compares the result with the Allen MERFISH
   atlas region by region (steps 01 and 04 to 08).

### Specific Steps

#### a. Nucleus segmentation (`segmentation/`, before the pipeline)

Nuclei were segmented on the RGB H&E image
with Cellpose-SAM (`cpsam`, Cellpose 4.0.8) at about 0.344 µm per pixel (half of the scan
resolution), with `cellprob_threshold` 0.0, `flow_threshold` 0.4, `tile_norm_blocksize` 256, `min_size`
25 px, `tile_overlap` 0.25, `bsize` 256 and no diameter rescaling. The mask and the image it was made on
were given to Space Ranger 4.0.1 with `--custom-segmentation-file` and
`--nucleus-expansion-distance-micron=20`. Both sections used these settings (2601: 107,384 nuclei;
260816: 93,181). The 2601 mask was made in a separate run with the same settings; the script here
produced the 260816 mask. The recipe was chosen on mouse brain H&E and is not a general one for other
tissues.

#### b. Cells segmentation (steps 02, 03)

Space Ranger expanded each nucleus by up to 20 µm into a cell. Every 2-µm barcode
inside a cell polygon was renamed to that cell, giving per-cell fragment records. A
5-kb cell × bin matrix was built with Signac, reduced by TF-IDF and LSI (components 2 to 30) and clustered
with Leiden (resolution 0.8). Cells in clusters of fewer than 10 cells were removed (2601: 76,369 of
76,371 cells kept; 260816: 73,600 of 74,942). Clusters were used only for this filter, not for typing.

#### c. Reference features (steps 00, 04)

Each cell was scored for six classes (excitatory neurons, inhibitory neurons, oligodendrocyte lineage,
astrocytes and ependymal cells, vascular cells, immune cells) with three references. For cell i and
class c the scores are P, G and E, each a count divided by n_i, the cell's total fragment count over all
5-kb bins.

1. *Paired-Tag H3K27ac signatures* (Zhu et al. 2021). Pseudobulk H3K27ac tracks of 162 adult mouse brain
   subclasses (Wang et al. 2026; serotonergic and non-GABAergic dopaminergic subclasses excluded) were
   assigned to the six classes by name (excitatory 74, inhibitory 74, astrocyte and ependymal 5,
   oligodendrocyte lineage 2, vascular 5, immune 2). Each track was averaged over 5-kb bins on
   chromosomes 1 to 19 and X, transformed as log(1 + x) and standardized across all bins of each
   subclass; ENCODE blacklist (v2) bins were then removed. Bin values were averaged over the subclasses
   of each class with equal weight. A bin was a candidate for a class only if that class had the
   highest mean; candidates were ranked by the difference to the highest other class and the top 250
   kept. The number 250 was chosen from 250 to 10,000 by twofold cross-validation over the reference
   subclasses (balanced accuracy 0.908), without SPACE-Tag-HD or MERFISH data. P = count in the class
   bins / n_i (Signac `GenomeBinMatrix`).
2. *Marker genes* (Allen Brain Cell Atlas scRNA-seq, Yao et al. 2023). The 22 of 34 atlas classes present
   in the forebrain were mapped to the six classes (ten glutamatergic to excitatory, eight GABAergic to
   inhibitory, one each to the other four). Class profiles were averaged over clusters weighted by cell
   number, then over atlas classes with equal weight. The 200 genes with the largest log fold change
   over the highest other class and a mean expression of at least 0.5 were kept. G = number of fragment
   midpoints in the gene bodies (Space Ranger mm10 annotation) extended by 10 kb on each side / n_i.
3. *Class-specific cCREs* (Zu et al. 2023). The 152 forebrain subclasses were grouped by name into ten
   coarse classes (cortical, hippocampal, amygdalar, thalamic and hypothalamic neurons,
   striatal-pallidal GABAergic neurons, telencephalic interneurons, astrocytes and ependymal cells,
   oligodendrocyte lineage, immune and vascular cells). Elements present in more than two of the ten
   were discarded and the rest extended by 250 bp on each side. For each set, the score was the number
   of fragment midpoints in the set / n_i, and E was the sum over the sets of the class: cortical,
   hippocampal, thalamic and amygdalar for excitatory neurons, striatal-pallidal and interneuron for
   inhibitory neurons, and their own sets for the oligodendrocyte lineage and astrocytes. The
   hypothalamic and immune-vascular sets were used only in the specificity filter. The atlas has one
   immune-vascular set that does not separate the two classes, so vascular and immune cells have no
   cCRE score.

#### d. Cell-type assignment (steps 05, 06)

Implemented in `assign_celltypes.py`. All three scores were log-transformed, and the Paired-Tag score
was also centred within each cell:

  P̃(c) = log(1 + 10⁴ P(c)) − mean over the six classes of log(1 + 10⁴ P(c′)),
  G̃(c) = log(1 + 10⁴ G(c)),  Ẽ(c) = log(1 + 10⁴ E(c)).

Each transformed score was then standardized across the cells of a section, separately for each class,
by subtracting the mean and dividing by the standard deviation over cells (z). The three standardized
scores were summed with equal weight, S(c) = z(P̃) + z(G̃) + z(Ẽ), with z(Ẽ) = 0 for vascular and immune
cells, and the molecular posterior p was the softmax of S over the six classes.

The posterior was then refined once using spatial neighbours. Each cell was linked to its 20 nearest
cells by centroid distance with weight exp[−(d/d₂₀)²], where d₂₀ is the distance to its 20th neighbour;
the focal cell is not its own neighbour. A link was removed when fewer than 75% of nine points spaced
evenly between 10% and 90% of its length lay on tissue. Tissue was defined on the Space Ranger hires H&E
image as maximum optical density over the RGB channels (natural log, −ln((I + 1)/256)) above 0.08,
followed by a 3 × 3 opening and a 5 × 5 closing. With m the weighted neighbour mean posterior and π the
section mean posterior,

  q(c) ∝ p(c) · [m(c) / π(c)]^λ, with λ = 1.0,

and class-wise multipliers then restore the section mean of every class, so the refinement moves labels
within a section without changing class proportions. Each cell takes the class with the highest calibrated q, and
that value is its confidence; no minimum is applied. No reads are pooled between cells. For cells with no neighbour left after gap
removal (2601: 120 cells; 260816: 1,312), m is set to their own posterior. The refinement changed 18.0% of
labels in 2601 and 18.9% in 260816 (`{sid}_celltypes_graph_qc.json`). Immune labels are not interpreted
and are shown as unassigned in the figures, because immune cells are scattered in the MERFISH reference
(same-class enrichment among the 20 nearest cells 1.07, versus 1.29 to 1.67 for the other five classes;
step 01, `neighbor_homotypy.py`).

#### e. MERFISH reference (step 01)

Allen Brain Cell Atlas MERFISH dataset C57BL6J-638850 with CCF annotation
(Yao et al. 2023). Glutamatergic classes were set to excitatory neurons, GABAergic classes to inhibitory
neurons, and atlas classes 30, 31, 33 and 34 to astrocytes and ependymal cells, oligodendrocyte lineage,
vascular cells and immune cells. Other classes were excluded.

#### f. Regional comparison with MERFISH (steps 07, 08)

Each H&E image was registered to the Allen CCFv3
with ABBA and BigWarp (manual; the exports ship in `data/registration/`), and each cell took the region at
its centroid. Regions were the isocortex, hippocampal formation, cortical subplate, olfactory areas,
striatum, thalamus, hypothalamus, fiber tracts and ventricular systems. MERFISH cells were assigned from
their atlas annotation, pooling sections 37 to 39. The enrichment of class c in region r was
E = (n_cr / n_r) / (n_c / n), with 0.5 added to every count. Localization agreement per class was the
correlation of log2 E between SPACE-Tag-HD and MERFISH across the nine regions; both Pearson and Spearman
are written to `localization_vs_merfish.csv`, and the Fig. 2 scatter shows Spearman. Composition agreement
was the mean absolute difference of n_cr / n_r. With nine regions per class, the correlations are
descriptive and no P values are reported.

#### g. Visualization (step 08)

Cell polygons are drawn on the Space Ranger hires H&E image; zoomed windows
are 427 µm on a side. In the cell-type maps each panel shows one class at the cell centroids, coloured
from a pale tint at score 0.30 to the full class colour at 0.70, with higher scores drawn last. Each
section is shown beside one MERFISH section at a comparable anteroposterior level (2601: section 40;
260816: section 38).

## 2. Quick start

Nucleus segmentation (one GPU), then SPACETag_HD-pipeline with the mask:

```bash
micromamba create -f segmentation/cellpose.yaml
sbatch segmentation/run_segmentation.sbatch section.ims section_nuclei   # from the repository root
# pipeline config: segmentation_file = section_nuclei/nuclei_mask.npy, image = section_nuclei/spaceranger-ready.jpg
```

Cell typing, from the pipeline outputs:

```bash
micromamba create -f environment.yml          # one environment for every step (or: sbatch celltyping/slurm/create_env.sbatch)
cp config/paths.example.sh config/paths.sh    # fill in input paths and OUT
bash run_all.sh config/paths.sh               # submits the whole chain to SLURM
bash run_all.sh config/paths.sh --local       # or runs it step by step without SLURM
```

`run_all.sh` submits every step with `afterok` dependencies and writes job IDs to `$OUT/logs/`. Each
step can also be run alone, e.g. `CONFIG=$PWD/config/paths.sh REPO=$PWD sbatch celltyping/slurm/04_features.sbatch 2601`.

### Reproducing manuscript Fig. 1h–k from the shipped data

`notebooks/fig1_hijk.ipynb` redraws the data panels of Fig. 1h–k (H&E windows with cell types, the five-class maps
against MERFISH section 38, the regional log2-enrichment heatmaps and the Spearman scatter) from `data/fig1/`
(5.4 MB) and `data/common/anatomy_palette.json` only, then checks the numbers behind the figure (73,600 cells,
windows of 417 and 259 cells, 45 points, Spearman's ρ 0.7053). It needs no cluster and no raw data:

```bash
micromamba create -f notebooks/environment.yml
micromamba run -n spacetag_hd_fig1 jupyter nbconvert --to notebook --execute notebooks/fig1_hijk.ipynb
```

The labels are those of the current code (all three scores log-transformed, as in the Methods).
`notebooks/fig1_hijk_earlier_labels.ipynb` draws the same panels with the labels of an earlier version (only the
Paired-Tag score log-transformed, commit `695136c`; see "Change after the reproduction check" below), kept for
provenance (windows of 417 and 261 cells, ρ 0.6945; inputs carry the suffix `_earlierlabels`).
`notebooks/export_fig1_inputs.py` wrote `data/fig1/`
from the outputs of each version; `data/fig1/MANIFEST.md5` lists the files and the notebook verifies them.
`data/common/anatomy_palette.json` (md5 0b67c257780917b35e4705bf6e349e5c) is the anatomy palette shared, byte for
byte, with [SPACE-Tag-MERFISH-benchmark](https://github.com/chaoyan115/SPACE-Tag-MERFISH-benchmark).

## 3. Steps

| Step | Script(s) | What it does | Main outputs (`$OUT/`) |
|---|---|---|---|
| seg | `segmentation/segment_nuclei_mouse_brain.py` | Cellpose-SAM nucleus mask on the H&E image, run before the pipeline (not part of `run_all.sh`) | `nuclei_mask.npy`, `spaceranger-ready.jpg`, `qc_montage.jpg`, `run_metadata.json` |
| 01 | `00_references/download_merfish.py`, `06_evaluation/merfish_reference.py`, `06_evaluation/neighbor_homotypy.py` | MERFISH cell table (C57BL6J-638850); six-class maps and counts; same-class neighbour enrichment versus within-division permutation (section 38) | `tables/merfish_reference_sixclass_counts.csv`, `tables/neighbor_homotypy_summary.csv` |
| 02 | `01_cells/translate_fragments.py` | 2-µm fragments to cells: barcodes inside a Space Ranger cell (`in_cell`) are renamed to the cell id | `fragments/{sid}_fragments_CELLS.bed.gz` |
| 03 | `02_object/cell_centroids.py`, `02_object/build_sc_object.R` | Cell centroids; 5-kb cell × bin matrix (Signac `GenomeBinMatrix`); TF-IDF, LSI (components 2 to 30), Leiden (resolution 0.8); cells in clusters of fewer than 10 cells are removed. Clusters are not used for typing | `objects/{sid}_CELLS_5k.rds`, `tables/{sid}_cells_meta.csv` |
| 04 | `03_features/map_pairedtag.R`, `features.py`, `combine_abc.py` | Per-cell reference scores: Paired-Tag H3K27ac class signatures, ABC top-200 marker genes (gene body ± 10 kb), Zu et al. class-specific cCREs | `tables/{sid}_pairedtag_percell.csv`, `_abc200_body_percell.csv`, `_ccre_specific_percell.csv`, `_pairedtag_abc200_percell.csv` |
| 05 | `04_assign/tissue_mask.py` | H&E tissue mask, used to cut spatial links across tissue gaps | `tables/{sid}_tissue_mask.npz` |
| 06 | `04_assign/assign_celltypes.py` | Six-class posterior and one-step spatial refinement over the 20 nearest cells (λ = 1.0); final cell-type labels | `tables/{sid}_celltypes_percell.csv.gz`, `{sid}_celltypes_graph_qc.json` |
| 07 | `05_registration/cells_to_ccf.py` | Cell centroid to Allen CCFv3 region through the ABBA/BigWarp registration export | `tables/{sid}_cells_ccf.csv` |
| 08 | `07_figures/build_tune_bundle.py`, `06_evaluation/localization_vs_merfish.py`, `07_figures/tune_render.py`, `07_figures/he_segmentation_mosaic.py` | Fig. 2 panels | `figures/`, `tables/localization_vs_merfish.csv`, `tables/he_segmentation_mosaic_regions.csv` |

Panel map: Fig. 2a, a′, a″ `he_segmentation_mosaic.py` and the anatomy page of `tune_render.py`;
Fig. 2b `tune_render.py` (`params_final_composite.json`); Fig. 2c, d `localization_vs_merfish.py`.

## 4. Inputs

Per section (set in `config/paths.sh`):

* `possorted_genome_bam_deduplicated_fragments2.bed.gz` from SPACETag_HD-pipeline (2-µm barcodes, MAPQ ≥ 30, deduplicated per barcode).
* Space Ranger `outs/` of the run with the nucleus mask: `barcode_mappings.parquet`, `segmented_outputs/` and `spatial/tissue_hires_image.png`.

Raw and processed data: [accession to be added].

## 5. Reference data

Shipped in `data/` (small, derived files):

| Path | Content | Source |
|---|---|---|
| `data/references/pairedtag_signatures_5kb/` | top-250 5-kb bins per class (+ cross-validation table) | built by `00_references/fetch_pairedtag.py` and `pairedtag_signatures.py` from the CATlas Paired-Tag H3K27ac subclass bigWigs (Zhu et al. 2021 method; Wang et al. 2026 atlas). Rebuild with `run_all.sh --rebuild-signatures` |
| `data/references/abc_class_genes/` | top-200 marker genes per class | Allen Brain Cell Atlas scRNA-seq (Yao et al. 2023), `00_references/provenance/abc_class_markers.py` |
| `data/references/zu_ccre_specific/` | class-specific cCREs (present in at most 2 of 10 coarse classes), ± 250 bp | Zu et al. 2023, `00_references/provenance/zu_specific_ccre.py` and `submit_zu_specific.sh` |
| `data/registration/{sid}_ccf_coords.tif.gz` | ABBA export: CCF coordinate (mm) of each pixel of the registered H&E image | manual ABBA/BigWarp registration in Fiji |

Downloaded separately:

* 10x Genomics mm10 reference `refdata-gex-mm10-2020-A` (`genes/genes.gtf`).
* BrainGlobe Allen mouse atlas, 25 µm: `allen_mouse_25um_v1.2` (`annotation.tiff`, `structures.json`), e.g. `brainglobe install -a allen_mouse_25um`.
* MERFISH cell table: made by `celltyping/00_references/download_merfish.py` (step 01 runs it if `MERFISH_SLIM` is missing).

## 6. Resources

Measured on the original runs (per section): segmentation on one GPU ~6.5 min at 81 GB peak (failed at
64 GB, so 150 GB is requested); fragment-to-cell translation ≤ 2 h; object 0.7 to 2.5 h at 28 GB
peak; features ~40 min at 13.5 GB; assignment ~4 min at 1 GB for both sections. Requests in
`celltyping/slurm/*.sbatch` include headroom.

## 7. Reproduction check

This repository was run end to end (`bash run_all.sh config/paths.sh`) on the NYGC cluster, in a fresh
environment built from `environment.yml` (python 3.11.17, numpy 1.24.4, pandas 2.0.3, scipy 1.10.1,
scikit-image 0.21.0, shapely 2.0.7, matplotlib-base 3.7.3, R 4.4.3, Seurat 5.4.0, SeuratObject 5.4.0,
Signac 1.16.0, leidenbase 0.1.36, Matrix 1.7-5, irlba 2.3.7, igraph 2.1.4, biovizBase 1.54.0). The
outputs were compared with the tables behind Fig. 2 (October 2026). The tissue mask, assignment and figure steps
(05, 06, 08) were rerun after the repository was reduced to the final typing: tissue masks, labels,
posteriors (max abs diff 4.4e-16), both comparison tables and all Fig. 2 PNGs were identical to the
outputs below.

| stage | 2601 | 260816 |
|---|---|---|
| per-cell fragment records | 342,364,507, same content; order of tied records differs (see note 1) | 280,418,238, byte-identical |
| cells kept after the cluster-size filter | 76,369 of 76,371 | 73,600 of 74,942 |
| per-cell feature tables (Paired-Tag, ABC200, Zu cCRE) | max abs diff 1.1e-15 | identical |
| cell-type labels | 0 mismatches | 0 mismatches |
| posteriors | max abs diff 4.4e-16 | identical |
| CCF region per cell | 0 mismatches over shared cells (note 2) | 0 mismatches |
| localization vs MERFISH, Spearman | 0.6406 (unchanged) | 0.6945 (unchanged) |
| H&E mosaic windows, cells | 508 / 362 | 417 / 261 |
| MERFISH six-class counts and homotypy | identical | |

Notes.
1. The original 2601 cell-fragment file was sorted with a non-stable `sort`, so records with the same
   coordinates can appear in a different order. Per-cell aggregates (count, summed start, summed end per
   cell and chromosome) are identical. Downstream matrices do not depend on record order.
2. The original 2601 CCF table was made from an earlier 76,364-cell object; this release assigns regions
   to the combined 76,369-cell object. 76,362 cells are shared and all get the same region. As a result
   7 more 2601 cells fall in the scored regions (63,427 vs 63,420), which moves the 2601 per-class Pearson
   and composition MAE of the MERFISH comparison in the fourth to fifth decimal; Spearman is unchanged.

### Change after the reproduction check: one transform for all three scores

The check above was run on the earlier version, in which only the Paired-Tag score was log-transformed;
the marker-gene score was a plain fraction per kb of interval and the cCRE score a plain fraction. The
current code applies log(1 + 10⁴ × fraction) to all three (`combine_abc.py`, `assign_celltypes.py`).
Compared with the earlier version, 94.0% (2601) and 86.5% (260816) of labels are unchanged (Cohen's kappa
0.93 and 0.84), and agreement with MERFISH is similar. Steps 04 (score combination), 06 and 08 of the
current code were rerun from the checked feature tables:

| stage | 2601 | 260816 |
|---|---|---|
| cell-type labels vs an independent implementation of the change | 0 mismatches | 0 mismatches |
| localization vs MERFISH, Spearman (earlier version) | 0.6228 (0.6406) | 0.7053 (0.6945) |
| labels changed by the spatial refinement | 18.0% | 18.9% |
| H&E mosaic windows, cells | 508 / 362 | 417 / 259 |

## 8. License

MIT, see `LICENSE`.
