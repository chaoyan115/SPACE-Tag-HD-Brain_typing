#!/bin/bash
#SBATCH --job-name=bt_merfish
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --no-requeue
# MERFISH reference: download the slim cell table if absent, six-class maps and counts, neighbour homotypy.
source "$REPO/celltyping/slurm/_common.sh"
[[ -s "$MERFISH_SLIM" ]] || "${RUN[@]}" python "$CT/00_references/download_merfish.py" "$MERFISH_SLIM"
"${RUN[@]}" python "$CT/06_evaluation/merfish_reference.py" "$MERFISH_SLIM" "$OUT"
"${RUN[@]}" python "$CT/06_evaluation/neighbor_homotypy.py" "$OUT" "$MERFISH_SLIM"
