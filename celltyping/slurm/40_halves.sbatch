#!/bin/bash
#SBATCH --job-name=bt_halves
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --no-requeue
# Inputs of the condition comparison in blind_select.py: H&E tissue mask and nucleus features, and
# split-half (A/B) versions of every reference feature.   usage: sbatch 40_halves.sbatch SID
source "$REPO/celltyping/slurm/_common.sh"
SID=$1; SRO=$(var SR_OUTS "$SID"); CB="$FRG/${SID}_fragments_CELLS.bed.gz"
need "$TAB/${SID}_cells_meta.csv" "$SRO/segmented_outputs/nucleus_segmentations.geojson" "$SRO/spatial/tissue_hires_image.png"
"${RUN[@]}" python "$CT/04_assign/extract_he_features.py" --sample "$SID" --cells "$TAB/${SID}_cells_meta.csv" \
  --geojson "$SRO/segmented_outputs/nucleus_segmentations.geojson" --image "$SRO/spatial/tissue_hires_image.png" \
  --scalefactors "$SRO/segmented_outputs/spatial/scalefactors_json.json" --output "$TAB/${SID}_he_features.csv" \
  --mask "$TAB/${SID}_tissue_mask.npz" --qc "$TAB/${SID}_he_qc.json"
"${RUN[@]}" Rscript "$CT/04_assign/score_pairedtag_halves.R" "$SID" "$OBJ/${SID}_CELLS_5k.rds" "$PT_SIG" "$TAB/${SID}_pairedtag_halves.csv"
"${RUN[@]}" python "$CT/04_assign/count_feature_halves.py" "$SID" "$CB" "$TAB/${SID}_cells_meta.csv" "$ABC_GENES" "$GTF" "$ZU_SPEC" \
  "$TAB/${SID}_feature_halves.csv" "$TAB/${SID}_feature_half_manifest.csv"
