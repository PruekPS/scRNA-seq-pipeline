#!/bin/bash
#SBATCH --job-name=wt-cdr3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64gb
#SBATCH --time=2-00:00:00
#SBATCH --mail-type=END,FAIL
#
# Optional: call TCR CDR3s from plain Parse WT reads with TRUST4 (docs/10-tcr.md).
#   1 fastq-extractor keeps candidate TCR/BCR reads with their raw barcode and UMI
#   2 scripts/18_wt_cdr3.py decode gives each cell one barcode (and thins, for FRACTIONS)
#   3 run-trust4 assembles and annotates each subset, starting from those reads
#
# Usage (from the repo root; install first with envs/install_trust4.slurm):
#   sbatch --account=<g> --qos=<q> --output=<logs>/wt-cdr3-%j.out pipeline/run_wt_cdr3.slurm \
#     OUT_DIR R1.fastq.gz R2.fastq.gz process/barcode_data.csv VDJC_FASTA IMGT_FASTA
# Environment:
#   TRUST4_ENV  conda env prefix holding run-trust4 (required)
#   FRACTIONS   read shares to run (default "1"; a benchmark uses e.g. "1 0.5 0.25 0.125")
#   DECODE_EXTRA  extra flags for decode, e.g. "--max-mismatch 2" for lenient barcodes
#   BC_FORMAT   barcode and UMI positions in R2, 0-based inclusive, bc1 then bc2 then bc3.
#               The default is the v3/v4 layout: UMI 1-10, bc3 11-18, bc2 31-38, bc1 51-58 (1-based).
#
# Results: OUT_DIR/f<FRACTION>/all_barcode_airr.tsv, and OUT_DIR/total_reads.txt.

set -euo pipefail

OUT_DIR="${1:?Usage: run_wt_cdr3.slurm OUT_DIR R1 R2 BARCODE_DATA VDJC_FASTA IMGT_FASTA}"
R1="${2:?need R1 (cDNA) fastq}"
R2="${3:?need R2 (barcode) fastq}"
BARCODE_DATA="${4:?need split-pipe process/barcode_data.csv}"
VDJC="${5:?need the TRUST4 -f V/D/J/C fasta}"
IMGT="${6:?need the TRUST4 --ref IMGT+C fasta}"
: "${TRUST4_ENV:?set TRUST4_ENV to the conda env holding run-trust4 (see envs/install_trust4.slurm)}"
FRACTIONS="${FRACTIONS:-1}"
BC_FORMAT="${BC_FORMAT:-bc:50:57,bc:30:37,bc:10:17,um:0:9}"
THREADS="${SLURM_CPUS_PER_TASK:-4}"

cd "${SLURM_SUBMIT_DIR:-.}"
[[ -f pipeline/activate_env.sh ]] || { echo "ERROR: submit this job from the pipeline folder" >&2; exit 1; }
source pipeline/activate_env.sh scrna
mkdir -p "${OUT_DIR}"

if [[ ! -s "${OUT_DIR}/extract.done" ]]; then
  "${TRUST4_ENV}/bin/fastq-extractor" -t "${THREADS}" -f "${VDJC}" -o "${OUT_DIR}/all_toassemble" \
    -u "${R1}" --barcode "${R2}" --UMI "${R2}" --readFormat "${BC_FORMAT}"
  zcat "${R1}" | awk 'END{print NR/4}' > "${OUT_DIR}/total_reads.txt"
  echo done > "${OUT_DIR}/extract.done"
fi
echo "total read pairs: $(cat "${OUT_DIR}/total_reads.txt")"

for FRACTION in ${FRACTIONS}; do
  RUN="${OUT_DIR}/f${FRACTION}"
  python scripts/18_wt_cdr3.py decode --input-prefix "${OUT_DIR}/all" --output-prefix "${RUN}/all" \
    --barcode-data "${BARCODE_DATA}" --fraction "${FRACTION}" ${DECODE_EXTRA:-}
  "${TRUST4_ENV}/bin/run-trust4" -f "${VDJC}" --ref "${IMGT}" -t "${THREADS}" -o all --od "${RUN}" \
    -u "${RUN}/all_toassemble.fq" --barcode "${RUN}/all_toassemble_bc.fa" --UMI "${RUN}/all_toassemble_umi.fa" --stage 1
done
