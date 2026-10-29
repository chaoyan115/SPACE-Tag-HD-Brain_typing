#!/bin/bash
#SBATCH --job-name=bt_figures
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --no-requeue
# Fig. 3 panels: cell-type maps vs MERFISH and anatomy key, regional enrichment and scatter, H&E mosaic.
source "$REPO/celltyping/slurm/_common.sh"
COND=af_distance20_lambda1p0   # name of the typing in the bundles and figure labels
"${RUN[@]}" python "$CT/07_figures/build_tune_bundle.py" "$TAB" "$MERFISH_SLIM" "$OUT"
"${RUN[@]}" python "$CT/06_evaluation/localization_vs_merfish.py" "$OUT" "$COND"
"${RUN[@]}" python "$CT/07_figures/tune_render.py" "$CT/07_figures/params_final_composite.json" "$OUT"
"${RUN[@]}" python "$CT/07_figures/he_segmentation_mosaic.py" "$TAB" "$OUT" "$SR_OUTS_2601" "$SR_OUTS_260816" "$COND"
