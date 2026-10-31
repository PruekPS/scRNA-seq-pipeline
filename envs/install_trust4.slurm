#!/bin/bash
#SBATCH --job-name=trust4-env
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16gb
#SBATCH --time=01:00:00
#SBATCH --mail-type=END,FAIL
#
# Creates a SEPARATE conda env for TRUST4 (Song et al., Nat Methods 2021), used by
# pipeline/run_wt_cdr3.slurm to call CDR3s from plain WT reads. No existing env is touched.
# Also fetches the human and mouse references from the TRUST4 repository at the
# installed version's tag, into REF_DIR.
#
# Usage: sbatch --account=<g> --qos=<q> envs/install_trust4.slurm /path/to/envs/trust4 /path/to/trust4_refs

set -euo pipefail

ENV_PREFIX="${1:?Usage: sbatch ... envs/install_trust4.slurm ENV_PREFIX REF_DIR}"
REF_DIR="${2:?Usage: sbatch ... envs/install_trust4.slurm ENV_PREFIX REF_DIR}"

module load conda 2>/dev/null || module load mamba 2>/dev/null || true

if [[ ! -x "${ENV_PREFIX}/bin/run-trust4" ]]; then
  conda create -y -p "${ENV_PREFIX}" --override-channels -c conda-forge -c bioconda trust4
fi
conda list -p "${ENV_PREFIX}" | grep -E "^(trust4|samtools|perl) "

VERSION=$(conda list -p "${ENV_PREFIX}" | awk '$1=="trust4"{print $2}')
mkdir -p "${REF_DIR}"
BASE="https://raw.githubusercontent.com/liulab-dfci/TRUST4/v${VERSION}"
for f in hg38_bcrtcr.fa human_IMGT+C.fa mouse/GRCm38_bcrtcr.fa mouse/mouse_IMGT+C.fa; do
  [[ -s "${REF_DIR}/$(basename "$f")" ]] || curl -fsSL "${BASE}/${f}" -o "${REF_DIR}/$(basename "$f")"
done
echo "${VERSION}" > "${REF_DIR}/TRUST4_VERSION.txt"
(cd "${REF_DIR}" && sha256sum ./*.fa > SHA256SUMS.txt)

"${ENV_PREFIX}/bin/run-trust4" 2>&1 | grep -E -- "--(UMI|readFormat|barcode|barcodeWhitelist|stage) " || true
for f in "${REF_DIR}"/*.fa; do echo "$(basename "$f"): $(grep -c '>' "$f") sequences"; done
echo "OK: TRUST4 ${VERSION} in ${ENV_PREFIX}, references in ${REF_DIR}"
