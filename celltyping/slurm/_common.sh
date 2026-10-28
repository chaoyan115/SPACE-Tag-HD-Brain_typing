# Sourced by every step. Needs CONFIG (absolute path of config/paths.sh) and REPO in the environment.
set -euo pipefail
: "${CONFIG:?set CONFIG to the absolute path of config/paths.sh}"
: "${REPO:?set REPO to the repository root}"
source "$CONFIG"
CT="$REPO/celltyping"
if [[ -n "${ENV_PREFIX:-}" ]]; then RUN=("$MAMBA" run -p "$ENV_PREFIX"); else RUN=("$MAMBA" run -n "$ENV_NAME"); fi
TAB="$OUT/tables"; OBJ="$OUT/objects"; FRG="$OUT/fragments"; FIG="$OUT/figures"
mkdir -p "$TAB" "$OBJ" "$FRG" "$FIG" "$OUT/inputs" "$OUT/logs" "$OUT/references" "$OUT/registration"
var() { local n="$1_$2"; echo "${!n:?config variable $n is not set}"; }   # var FRAG2 2601 -> $FRAG2_2601
need() { for f in "$@"; do [[ -s "$f" ]] || { echo "FATAL: missing input $f" >&2; exit 1; }; done; }
