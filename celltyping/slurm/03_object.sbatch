#!/bin/bash
#SBATCH --job-name=bt_object
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --no-requeue
# Cell centroids + 5-kb cell x bin matrix (Signac GenomeBinMatrix) + LSI/Leiden cluster-size filter.
# usage: sbatch 03_object.sbatch SID
source "$REPO/celltyping/slurm/_common.sh"
SID=$1; SRO=$(var SR_OUTS "$SID"); CB="$FRG/${SID}_fragments_CELLS.bed.gz"
need "$CB" "$SRO/segmented_outputs/cell_segmentations.geojson"
"${RUN[@]}" python "$CT/02_object/cell_centroids.py" "$(dirname "$SRO")" "$TAB/${SID}_centroids.csv"
"${RUN[@]}" Rscript "$CT/02_object/build_sc_object.R" "$SID" "$CB" "$TAB/${SID}_centroids.csv" \
  "$OBJ/${SID}_CELLS_5k.rds" "$TAB/${SID}_cells_meta.csv"
