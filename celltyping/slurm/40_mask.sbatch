#!/bin/bash
#SBATCH --job-name=bt_mask
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
# H&E tissue mask that cuts spatial links across tissue gaps.   usage: sbatch 40_mask.sbatch SID
source "$REPO/celltyping/slurm/_common.sh"
SID=$1; SRO=$(var SR_OUTS "$SID")
need "$SRO/spatial/tissue_hires_image.png" "$SRO/segmented_outputs/spatial/scalefactors_json.json"
"${RUN[@]}" python "$CT/04_assign/tissue_mask.py" "$SRO/spatial/tissue_hires_image.png" \
  "$SRO/segmented_outputs/spatial/scalefactors_json.json" "$TAB/${SID}_tissue_mask.npz"
