#!/bin/bash
# Optional: R packages for step 01b (ambient RNA): SoupX (CRAN) and decontX (Bioconductor).
# Run ONCE, as a job on a compute node, never the login node.
#
# They go into their own small environment, scrna-ambient, not into scrna. Adding decontX to
# the large scrna environment makes conda solve against every package already there; on one
# cluster that solve crashed (libmamba) or ran for over 45 minutes (classic solver). A separate
# environment leaves scrna exactly as it was. 01b finds scrna-ambient by itself.
#
# decontX comes precompiled from bioconda (bioconductor-decontx). conda-forge's newest r-soupx
# is built for an old R, so SoupX (pure R) comes from CRAN at a fixed version.
#
# Usage (from the top of this repository):
#   sbatch --account=<GROUP> --qos=<QOS> --cpus-per-task=4 --mem=16gb --time=02:00:00 \
#     --output=ambient-install-%j.out --wrap="bash envs/install_ambient.sh"
# Optional argument: another environment name (default scrna-ambient).
set -euo pipefail

ENV_NAME="${1:-scrna-ambient}"
module load conda 2>/dev/null || module load mamba 2>/dev/null || true
eval "$(conda shell.bash hook)"

if conda env list | awk '{print $1}' | grep -qx "${ENV_NAME}"; then
  echo "=== ${ENV_NAME} exists; adding only what is missing ==="
else
  echo "=== creating ${ENV_NAME}: R 4.5, decontX (bioconda), Seurat (SoupX needs it) ==="
  conda create -y -n "${ENV_NAME}" --override-channels -c conda-forge -c bioconda \
    r-base=4.5 bioconductor-decontx r-remotes r-matrix r-seurat r-ggplot2
fi

echo "=== SoupX 1.6.2 from CRAN ==="
conda run -n "${ENV_NAME}" Rscript -e \
  'if (!requireNamespace("SoupX", quietly = TRUE)) remotes::install_version("SoupX", version = "1.6.2", repos = "https://cloud.r-project.org", upgrade = "never")'

echo "=== check ==="
conda run -n "${ENV_NAME}" Rscript -e \
  'for (p in c("SoupX", "decontX")) cat(p, as.character(packageVersion(p)), "\n")'
echo "Done. 01b_ambient_rna.py will use ${ENV_NAME}'s Rscript (or pass --rscript)."
