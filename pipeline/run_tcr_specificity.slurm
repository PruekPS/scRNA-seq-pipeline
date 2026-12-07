#!/bin/bash
#SBATCH --job-name=scrna-tcr-spec
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48gb
#SBATCH --time=04:00:00
#SBATCH --mail-type=END,FAIL
#
# Optional step 13b: TCR specificity groups (TCRdist3). Needs the scrna-tcrdist environment
# (envs/install_tcrdist.sh, once) and tcr_cells.csv from step 13 run with --cell-table
# (TCR_ANALYSIS_EXTRA="--cell-table" with pipeline/run_tcr.slurm).
#
# Usage (from the repo root); everything after CELL_TABLE and OUT_DIR goes to 13b unchanged:
#   sbatch --account=<g> --qos=<q> --output=<logs>/tcr-spec-%j.out pipeline/run_tcr_specificity.slurm \
#     OUT/13_tcr_results/tcr_cells.csv OUT/13b_tcr_specificity --organism human \
#     --cell-types "CD8 T" --exclude-labels "CD8 naive" --focal-samples post
# Memory: about 0.55 GB x (clones / 1000)^2, measured: 16 GB at 5,400 clones; 48 GB covers about 9,000.

set -euo pipefail
CELL_TABLE="${1:?Usage: run_tcr_specificity.slurm CELL_TABLE OUT_DIR [13b options]}"
OUT_DIR="${2:?need an output folder}"
shift 2
ENV_NAME="${TCRDIST_ENV:-scrna-tcrdist}"

cd "${SLURM_SUBMIT_DIR:-.}"
[[ -f pipeline/activate_env.sh ]] || { echo "ERROR: submit this job from the pipeline folder: cd /path/to/scRNA-seq-pipeline" >&2; exit 1; }
source pipeline/activate_env.sh "${ENV_NAME}"
# parasail (used by tcrdist3) needs the environment's own C++ library ahead of the system one
export LD_LIBRARY_PATH="${CONDA_PREFIX}/lib:${LD_LIBRARY_PATH:-}"

python scripts/13b_tcr_specificity.py --cell-table "${CELL_TABLE}" --output-dir "${OUT_DIR}" \
  --cpus "${SLURM_CPUS_PER_TASK:-1}" "$@"
echo "TCR specificity done: ${OUT_DIR}"
