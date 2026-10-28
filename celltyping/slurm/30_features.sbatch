#!/bin/bash
#SBATCH --job-name=bt_features
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --no-requeue
# Reference features per cell: Paired-Tag signature scores, ABC200 marker-gene and Zu class-specific cCRE
# counts, and the Paired-Tag + ABC200 combination.   usage: sbatch 30_features.sbatch SID
source "$REPO/celltyping/slurm/_common.sh"
SID=$1; CB="$FRG/${SID}_fragments_CELLS.bed.gz"
need "$OBJ/${SID}_CELLS_5k.rds" "$TAB/${SID}_cells_meta.csv" "$GTF"
"${RUN[@]}" Rscript "$CT/03_features/map_pairedtag.R" "$SID" "$OBJ/${SID}_CELLS_5k.rds" "$PT_SIG" "$TAB/${SID}_pairedtag_percell.csv"
"${RUN[@]}" python "$CT/03_features/features.py" "$SID" "$CB" "$TAB/${SID}_cells_meta.csv" "$ZU_SPEC" "$ABC_GENES" "$GTF" "$TAB"
"${RUN[@]}" python "$CT/03_features/combine_abc.py" "$SID" "$TAB/${SID}_pairedtag_percell.csv" \
  "$TAB/${SID}_abc200_body_percell.csv" "$TAB/${SID}_abc200_body_kb.csv" "$TAB/${SID}_pairedtag_abc200_percell.csv"
