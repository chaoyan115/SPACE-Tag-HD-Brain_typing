#!/bin/bash
#SBATCH --job-name=STagHD_nucseg
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=150G
#SBATCH --time=04:00:00
#SBATCH --no-requeue
#SBATCH --output=nucseg_%j.out
#SBATCH --error=nucseg_%j.err
#
# MOUSE BRAIN nucleus segmentation on a GPU node.
# Usage (from the repository root): sbatch segmentation/run_segmentation.sbatch <H&E image (.ims/.jpg/.png/.tif)> <outdir> [extra script args]
#   e.g. sbatch segmentation/run_segmentation.sbatch /path/section.ims /path/section_nuclei
# Memory: a 24,064 x 27,648 px image peaked at 81 GB and failed at 64 GB, hence 150 GB.
# Edit the environment lines below for your site (CELLPOSE_ENV, or activate the env yourself).
set -euo pipefail

IMAGE="${1:?Usage: sbatch segmentation/run_segmentation.sbatch <image> <outdir> [args]}"
OUTDIR="${2:?missing outdir}"
shift 2
# sbatch runs a spooled copy of this file, so the script is found from the submit directory:
# submit from the repository root, or set SEGMENT_PY.
SEGMENT_PY="${SEGMENT_PY:-${SLURM_SUBMIT_DIR:-$PWD}/segmentation/segment_nuclei_mouse_brain.py}"
[[ -s "$SEGMENT_PY" ]] || { echo "ERROR: script not found at $SEGMENT_PY (set SEGMENT_PY)" >&2; exit 1; }

if [[ -n "${CELLPOSE_ENV:-}" ]]; then
    eval "$(micromamba shell hook --shell bash)"
    micromamba activate "$CELLPOSE_ENV"
fi
export PYTHONNOUSERSITE=1
mkdir -p "$OUTDIR"
python "$SEGMENT_PY" --image "$IMAGE" --outdir "$OUTDIR" "$@"
