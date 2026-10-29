#!/bin/bash
#SBATCH --job-name=bt_assign
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --no-requeue
# Six-class posterior and one-step spatial refinement (20 nearest cells, lambda 1.0).   usage: sbatch 06_assign.sbatch SID
source "$REPO/celltyping/slurm/_common.sh"
SID=$1; SRO=$(var SR_OUTS "$SID")
need "$TAB/${SID}_pairedtag_percell.csv" "$TAB/${SID}_pairedtag_abc200_percell.csv" "$TAB/${SID}_ccre_specific_percell.csv" \
  "$TAB/${SID}_cells_meta.csv" "$TAB/${SID}_tissue_mask.npz"
"${RUN[@]}" python "$CT/04_assign/assign_celltypes.py" "$SID" "$TAB/${SID}_pairedtag_percell.csv" \
  "$TAB/${SID}_pairedtag_abc200_percell.csv" "$TAB/${SID}_ccre_specific_percell.csv" "$TAB/${SID}_cells_meta.csv" \
  "$SRO/segmented_outputs/spatial/scalefactors_json.json" "$TAB/${SID}_tissue_mask.npz" "$TAB"
