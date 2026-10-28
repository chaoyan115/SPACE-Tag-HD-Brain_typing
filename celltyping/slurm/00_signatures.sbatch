#!/bin/bash
#SBATCH --job-name=bt_signatures
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --no-requeue
# OPTIONAL. Rebuild the Paired-Tag 5-kb class signatures from the public CATlas bigWigs (~GBs of downloads).
# The signatures used in the paper ship in data/references/pairedtag_signatures_5kb; to use a rebuild,
# point PT_SIG in config/paths.sh at $OUT/references/pairedtag/signatures_5kb.
source "$REPO/celltyping/slurm/_common.sh"
REF="$OUT/references/pairedtag"; mkdir -p "$REF"
"${RUN[@]}" python "$CT/00_references/fetch_pairedtag.py" "$REF"
"${RUN[@]}" python "$CT/00_references/pairedtag_signatures.py" "$REF"
