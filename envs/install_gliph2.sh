#!/bin/bash
# Optional: environment for step 13c (GLIPH2 through turboGliph). Run ONCE, as a job on a compute node,
# never the login node. Its own environment, scrna-gliph2; scrna is not touched.
#
# turboGliph is not in a Bioconductor release (it exists only on Bioconductor's devel branch), so its
# source is cloned from git.bioconductor.org and the commit is recorded in COMMIT.txt next to it.
# Compiled R packages it needs (stringi, utf8) failed to build from source on one cluster and grr has
# left CRAN, so these come prebuilt from conda-forge; the rest of its dependencies come from CRAN.
#
# Usage (from the top of this repository):
#   sbatch --account=<GROUP> --qos=<QOS> --cpus-per-task=2 --mem=16gb --time=02:00:00 \
#     --output=gliph2-install-%j.out --wrap="bash envs/install_gliph2.sh /path/to/software/turboGliph"
# First argument: where to keep the turboGliph source. Optional second: environment name (default scrna-gliph2).
set -euo pipefail

SRC="${1:?Usage: bash envs/install_gliph2.sh SOURCE_DIR [ENV_NAME]}"
ENV_NAME="${2:-scrna-gliph2}"
module load conda 2>/dev/null || module load mamba 2>/dev/null || true
eval "$(conda shell.bash hook)"

if ! conda env list | awk '{print $1}' | grep -qx "${ENV_NAME}"; then
  echo "=== creating ${ENV_NAME} ==="
  conda create -y -n "${ENV_NAME}" --solver classic --override-channels -c conda-forge \
    r-base=4.5 r-stringi r-utf8 r-pillar r-tibble r-stringr r-dplyr r-grr r-doparallel r-foreach r-igraph \
    r-stringdist r-data.table r-plyr r-visnetwork r-ggseqlogo git
fi
RS="$(conda run -n "${ENV_NAME}" which Rscript)"
R="$(dirname "${RS}")/R"

if ! "${RS}" -e 'quit(status = !requireNamespace("turboGliph", quietly = TRUE))'; then
  mkdir -p "$(dirname "${SRC}")"
  [[ -d "${SRC}" ]] || conda run -n "${ENV_NAME}" git clone --depth 1 --branch devel \
    https://git.bioconductor.org/packages/turboGliph "${SRC}"
  (cd "${SRC}" && conda run -n "${ENV_NAME}" git log -1 --format="%H %ci" | tee COMMIT.txt)
  SRC="${SRC}" "${RS}" -e '
    d <- read.dcf(file.path(Sys.getenv("SRC"), "DESCRIPTION"))
    f <- function(x) if (x %in% colnames(d)) trimws(gsub("\\(.*?\\)", "", strsplit(d[, x], ",")[[1]])) else character()
    need <- setdiff(c(f("Depends"), f("Imports")), c("R", rownames(installed.packages())))
    cat("CRAN packages to install:", need, "\n")
    if (length(need)) install.packages(need, repos = "https://cloud.r-project.org")'
  "${R}" CMD INSTALL "${SRC}"
fi
"${RS}" -e 'suppressMessages(library(turboGliph)); cat("turboGliph", as.character(packageVersion("turboGliph")), "works\n")'
echo "Done. Run step 13c with: conda run -n ${ENV_NAME} Rscript scripts/13c_gliph2.R ..."
