#!/bin/bash
# Run the whole cell-typing chain for every section in config/paths.sh.
#   bash run_all.sh config/paths.sh                       submit all steps to SLURM with afterok dependencies
#   bash run_all.sh config/paths.sh --local               run the steps one after another on this machine
#   bash run_all.sh config/paths.sh --rebuild-signatures  also rebuild the Paired-Tag signatures first
# Manual step not re-run here: the ABBA/BigWarp registration (its exports ship in data/registration).
set -euo pipefail
[[ $# -ge 1 ]] || { sed -n 2,6p "$0"; exit 1; }
export CONFIG=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
export REPO=$(cd "$(dirname "$0")" && pwd)
LOCAL=0; SIG=0
for a in "${@:2}"; do case $a in --local) LOCAL=1;; --rebuild-signatures) SIG=1;; *) echo "unknown option $a" >&2; exit 1;; esac; done
source "$CONFIG"
mkdir -p "$OUT/logs"
S="$REPO/celltyping/slurm"

if [[ $LOCAL == 1 ]]; then
  step() { echo "== $*"; bash "$S/$1" "${@:2}"; }
  [[ $SIG == 1 ]] && step 00_signatures.sbatch
  step 01_merfish.sbatch
  for sid in $SAMPLES; do
    for st in 02_cells 03_object 04_features 05_mask 06_assign 07_ccf; do step $st.sbatch "$sid"; done
  done
  step 08_figures.sbatch
  exit 0
fi

sub() {   # sub NAME DEPENDENCY SCRIPT [ARGS]
  local dep=()
  [[ -n "$2" ]] && dep=(--dependency=afterok:$2)
  sbatch --parsable --partition="${PARTITION:-cpu}" --export=ALL "${dep[@]}" \
    --output="$OUT/logs/%x_$1_%j.out" "$S/$3" "${@:4}"
}
J=$(mktemp); trap 'rm -f "$J"' EXIT
sig=""; [[ $SIG == 1 ]] && sig=$(sub signatures "" 00_signatures.sbatch)
mer=$(sub merfish "" 01_merfish.sbatch)
fig_dep=""
for sid in $SAMPLES; do
  c=$(sub "$sid" "" 02_cells.sbatch "$sid")
  o=$(sub "$sid" "$c" 03_object.sbatch "$sid")
  f=$(sub "$sid" "${o}${sig:+:$sig}" 04_features.sbatch "$sid")
  m=$(sub "$sid" "" 05_mask.sbatch "$sid")
  a=$(sub "$sid" "$f:$m" 06_assign.sbatch "$sid")
  g=$(sub "$sid" "$o" 07_ccf.sbatch "$sid")
  fig_dep+="${fig_dep:+:}$a:$g"
  printf '%s\tcells %s object %s features %s mask %s assign %s ccf %s\n' "$sid" "$c" "$o" "$f" "$m" "$a" "$g" | tee -a "$J"
done
fig=$(sub figures "$fig_dep:$mer" 08_figures.sbatch)
printf 'merfish %s  figures %s\n' "$mer" "$fig" | tee -a "$J"
cp "$J" "$OUT/logs/job_ids_$(date +%Y%m%d_%H%M%S).txt"
echo "logs: $OUT/logs"
