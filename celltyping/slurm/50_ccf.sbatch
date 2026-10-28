#!/bin/bash
#SBATCH --job-name=bt_ccf
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --no-requeue
# Cells -> Allen CCF region from the shipped ABBA registration export.   usage: sbatch 50_ccf.sbatch SID
source "$REPO/celltyping/slurm/_common.sh"
SID=$1; SRO=$(var SR_OUTS "$SID")
REGTIF="$OUT/registration/${SID}_ccf_coords.tif"
[[ -s "$REGTIF" ]] || gzip -dc "$REPO/data/registration/${SID}_ccf_coords.tif.gz" > "$REGTIF"
need "$TAB/${SID}_cells_meta.csv" "$ATLAS_DIR/annotation.tiff"
"${RUN[@]}" python "$CT/05_registration/cells_to_ccf.py" "$REGTIF" "$TAB/${SID}_cells_meta.csv" \
  "$SRO/spatial/tissue_hires_image.png" "$SRO/segmented_outputs/spatial/scalefactors_json.json" \
  "$(var ORIENT "$SID")" "$(var REG_SCALEF "$SID")" "$ATLAS_DIR" "$TAB/${SID}_cells_ccf.csv"
