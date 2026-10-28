#!/bin/bash
#SBATCH --job-name=bt_cells
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --no-requeue
# 2-um fragments -> cell-level fragments: keep barcodes that Space Ranger places inside a cell
# (barcode_mappings.parquet, in_cell == True) and rewrite the barcode to the cell id. Order is unchanged,
# so the coordinate sort stays valid for tabix.   usage: sbatch 10_cells.sbatch SID
source "$REPO/celltyping/slurm/_common.sh"
SID=$1; FRAG2=$(var FRAG2 "$SID"); SRO=$(var SR_OUTS "$SID")
need "$FRAG2" "$SRO/barcode_mappings.parquet"
CB="$FRG/${SID}_fragments_CELLS.bed.gz"
"${RUN[@]}" python "$CT/01_cells/translate_fragments.py" --fragments "$FRAG2" \
  --mapping "$SRO/barcode_mappings.parquet" --cells | "${RUN[@]}" bgzip -@ 4 > "$CB"
"${RUN[@]}" tabix -f -p bed "$CB"
echo "$SID cell fragment records: $("${RUN[@]}" bgzip -dc "$CB" | wc -l)"
