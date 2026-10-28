#!/bin/bash
#SBATCH --job-name=bt_assign
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --no-requeue
# Cell-type posteriors and labels for every condition (molecular only, and each spatial graph x lambda),
# for all sections together. Fig. 3 uses label_distance20_lambda1p0.
source "$REPO/celltyping/slurm/_common.sh"
S="$OUT/samples.tsv"
printf 'sample_id\tpairedtag\tcombined\tccre_full\tcoordinates\tscalefactors\n' > "$S"
for SID in $SAMPLES; do
  SRO=$(var SR_OUTS "$SID")
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$SID" "$TAB/${SID}_pairedtag_percell.csv" "$TAB/${SID}_pairedtag_abc200_percell.csv" \
    "$TAB/${SID}_ccre_specific_percell.csv" "$TAB/${SID}_cells_meta.csv" "$SRO/segmented_outputs/spatial/scalefactors_json.json" >> "$S"
done
"${RUN[@]}" python "$CT/04_assign/blind_select.py" --samples "$S" --tables "$TAB"
