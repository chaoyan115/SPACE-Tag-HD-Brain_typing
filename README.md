# SPACE-Tag-HD brain cell typing

Code for cell segmentation-based, reference-guided cell typing of SPACE-Tag-HD H3K27ac data from two
coronal mouse brain sections (2601 and 260816), and for its comparison with the Allen Brain Cell Atlas
MERFISH reference (manuscript Fig. 3 and the Methods sections "Single-cell chromatin profiles",
"Cell-type reference features", "Cell-type assignment", "MERFISH reference" and "Regional comparison
with MERFISH").

The upstream processing (FASTQ to 2-µm fragment files, Space Ranger with nucleus segmentation) is in
[SPACETag_HD-pipeline](https://github.com/chaoyan115/SPACETag_HD-pipeline). This repository starts from
its outputs.

## Quick start

```bash
micromamba create -f environment.yml          # one environment for every step (or: sbatch celltyping/slurm/create_env.sbatch)
cp config/paths.example.sh config/paths.sh    # fill in input paths and OUT
bash run_all.sh config/paths.sh               # submits the whole chain to SLURM
bash run_all.sh config/paths.sh --local       # or runs it step by step without SLURM
```

`run_all.sh` submits every step with `afterok` dependencies and writes job IDs to `$OUT/logs/`. Each
step can also be run alone, e.g. `CONFIG=$PWD/config/paths.sh REPO=$PWD sbatch celltyping/slurm/30_features.sbatch 2601`.

## Steps

| Step | Script(s) | What it does | Main outputs (`$OUT/`) |
|---|---|---|---|
| 05 | `00_references/download_merfish.py`, `06_evaluation/merfish_reference.py`, `06_evaluation/neighbor_homotypy.py` | MERFISH cell table (C57BL6J-638850); six-class maps and counts; same-class neighbour enrichment versus within-division permutation (section 38) | `tables/merfish_reference_sixclass_counts.csv`, `tables/neighbor_homotypy_summary.csv` |
| 10 | `01_cells/translate_fragments.py` | 2-µm fragments to cells: barcodes inside a Space Ranger cell (`in_cell`) are renamed to the cell id | `fragments/{sid}_fragments_CELLS.bed.gz` |
| 20 | `02_object/cell_centroids.py`, `02_object/build_sc_object.R` | Cell centroids; 5-kb cell × bin matrix (Signac `GenomeBinMatrix`); TF-IDF, LSI (components 2 to 30), Leiden (resolution 0.8); cells in clusters of fewer than 10 cells are removed. Clusters are not used for typing | `objects/{sid}_CELLS_5k.rds`, `tables/{sid}_cells_meta.csv` |
| 30 | `03_features/map_pairedtag.R`, `features.py`, `combine_abc.py` | Per-cell reference scores: Paired-Tag H3K27ac class signatures, ABC top-200 marker genes (gene body ± 10 kb), Zu et al. class-specific cCREs | `tables/{sid}_pairedtag_percell.csv`, `_abc200_body_percell.csv`, `_ccre_specific_percell.csv`, `_pairedtag_abc200_percell.csv` |
| 40 | `04_assign/tissue_mask.py` | H&E tissue mask, used to cut spatial links across tissue gaps | `tables/{sid}_tissue_mask.npz` |
| 45 | `04_assign/assign_celltypes.py` | Six-class posterior and one-step spatial refinement over the 20 nearest cells (λ = 1.0); final cell-type labels | `tables/{sid}_celltypes_percell.csv.gz`, `{sid}_celltypes_graph_qc.json` |
| 50 | `05_registration/cells_to_ccf.py` | Cell centroid to Allen CCFv3 region through the ABBA/BigWarp registration export | `tables/{sid}_cells_ccf.csv` |
| 70 | `07_figures/build_tune_bundle.py`, `06_evaluation/localization_vs_merfish.py`, `07_figures/tune_render.py`, `07_figures/he_segmentation_mosaic.py` | Fig. 3 panels | `figures/`, `tables/localization_vs_merfish.csv`, `tables/he_segmentation_mosaic_regions.csv` |

Cell-type assignment (`assign_celltypes.py`). The molecular posterior over the six classes is the softmax
of the equal-weight sum of three standardized per-cell scores: Paired-Tag H3K27ac signature, ABC top-200
marker genes and Zu et al. class-specific cCREs (Vascular and Immune have no cCRE term). Each cell is then
linked to its 20 nearest cells with weight exp[−(d/d₂₀)²], where d₂₀ is the distance to its 20th
neighbour, and links crossing tissue gaps are removed. The posterior is updated once,
log q = log p + λ(log m − log π) with λ = 1.0, m the weighted neighbour mean posterior and π the section
mean, and class-wise multipliers restore the section mean of every class. The label is the class with the
highest refined posterior. No sequencing reads are pooled between cells. In the tables and figures this
typing is named `distance20_lambda1p0`.

Panel map: Fig. 3a, a′, a″ `he_segmentation_mosaic.py` and the anatomy page of `tune_render.py`;
Fig. 3b `tune_render.py` (`params_final_composite.json`); Fig. 3c, d `localization_vs_merfish.py`.

## Inputs

Per section (set in `config/paths.sh`):

* `possorted_genome_bam_deduplicated_fragments2.bed.gz` from SPACETag_HD-pipeline (2-µm barcodes, MAPQ ≥ 30, deduplicated per barcode).
* Space Ranger `outs/` of the run with the nucleus mask: `barcode_mappings.parquet`, `segmented_outputs/` and `spatial/tissue_hires_image.png`.

Raw and processed data: [accession to be added].

## Reference data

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
* MERFISH cell table: made by `celltyping/00_references/download_merfish.py` (step 05 runs it if `MERFISH_SLIM` is missing).

## Resources

Measured on the original runs (per section): fragment-to-cell translation ≤ 2 h; object 0.7 to 2.5 h at 28 GB
peak; features ~40 min at 13.5 GB; assignment ~4 min at 1 GB for both sections. Requests in
`celltyping/slurm/*.sbatch` include headroom.

## Reproduction check

This repository was run end to end (`bash run_all.sh config/paths.sh`) on the NYGC cluster, in a fresh
environment built from `environment.yml` (python 3.11.17, numpy 1.24.4, pandas 2.0.3, scipy 1.10.1,
scikit-image 0.21.0, shapely 2.0.7, matplotlib-base 3.7.3, R 4.4.3, Seurat 5.4.0, SeuratObject 5.4.0,
Signac 1.16.0, leidenbase 0.1.36, Matrix 1.7-5, irlba 2.3.7, igraph 2.1.4, biovizBase 1.54.0). The
outputs were compared with the tables behind Fig. 3 (October 2026). The tissue mask, assignment and figure steps
(40, 45, 70) were rerun after the repository was reduced to the final typing: tissue masks, labels,
posteriors (max abs diff 4.4e-16), both comparison tables and all Fig. 3 PNGs were identical to the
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

## License

MIT, see `LICENSE`.
