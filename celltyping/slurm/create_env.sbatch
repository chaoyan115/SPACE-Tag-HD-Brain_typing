#!/bin/bash
#SBATCH --job-name=bt_env
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --no-requeue
# Build the single analysis environment from environment.yml.
# usage: sbatch --chdir=<repo> --output=<log> celltyping/slurm/create_env.sbatch [ENV_PREFIX]
set -euo pipefail
MAMBA=${MAMBA:-micromamba}
PREFIX=${1:-}
if [[ -n "$PREFIX" ]]; then
  "$MAMBA" create -y -p "$PREFIX" -f environment.yml
  RUN=("$MAMBA" run -p "$PREFIX")
else
  "$MAMBA" create -y -f environment.yml
  RUN=("$MAMBA" run -n spacetag_hd_typing)
fi
# EnsDb.Mmusculus.v79 falls back to pak if the conda package was not available
"${RUN[@]}" Rscript -e 'if (!requireNamespace("EnsDb.Mmusculus.v79", quietly=TRUE)) pak::pkg_install("bioc::EnsDb.Mmusculus.v79")'
"${RUN[@]}" Rscript -e 'for (p in c("Signac","Seurat","SeuratObject","leidenbase","EnsDb.Mmusculus.v79","GenomicRanges")) cat(p, as.character(packageVersion(p)), "\n")'
"${RUN[@]}" python -c 'import numpy, pandas, scipy, skimage, shapely, PIL, matplotlib, pyarrow, tifffile, h5py, pyBigWig; print("python ok", numpy.__version__, pandas.__version__, scipy.__version__)'
"${RUN[@]}" bgzip --version | head -1
