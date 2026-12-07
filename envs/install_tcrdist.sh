#!/bin/bash
# Optional: environment for step 13b (TCR specificity groups): tcrdist3 0.2.2, with OLGA, pwseqdist and
# networkx. Run ONCE, as a job on a compute node, never the login node. The classic conda solver is
# used because the default (libmamba) crashed with a bus error on one cluster.
#
# It is its own environment, scrna-tcrdist, because tcrdist3 0.2.2 needs pandas < 2 (it calls
# DataFrame.append), while scrna has pandas 2. Nothing in scrna is touched. OLGA's generation models
# (human and mouse, alpha and beta) come inside the olga package; nothing else is downloaded.
#
# Usage (from the top of this repository):
#   sbatch --account=<GROUP> --qos=<QOS> --cpus-per-task=2 --mem=16gb --time=01:30:00 \
#     --output=tcrdist-install-%j.out --wrap="bash envs/install_tcrdist.sh"
# Optional argument: another environment name (default scrna-tcrdist).
set -euo pipefail

ENV_NAME="${1:-scrna-tcrdist}"
module load conda 2>/dev/null || module load mamba 2>/dev/null || true
eval "$(conda shell.bash hook)"

if conda env list | awk '{print $1}' | grep -qx "${ENV_NAME}"; then
  echo "=== ${ENV_NAME} exists; adding only what is missing ==="
else
  echo "=== creating ${ENV_NAME} ==="
  conda create -y -n "${ENV_NAME}" --solver classic --override-channels -c conda-forge -c bioconda \
    python=3.10 numpy=1.26 "pandas=1.5" scipy numba scikit-learn statsmodels matplotlib networkx parasail-python
fi
PY="$(conda run -n "${ENV_NAME}" which python)"
"${PY}" -m pip install --no-cache-dir "tcrdist3==0.2.2"

echo "=== check ==="
LD_LIBRARY_PATH="$(dirname "$(dirname "${PY}")")/lib:${LD_LIBRARY_PATH:-}" "${PY}" - <<'EOF'
import importlib.metadata as md
import pandas as pd
for p in ("tcrdist3", "pwseqdist", "olga", "networkx", "numpy", "pandas"):
    print(f"{p:16s}", md.version(p))
import parasail
print(f"{'parasail':16s}", parasail.__version__)
from tcrdist.repertoire import TCRrep
df = pd.DataFrame({"cdr3_a_aa": ["CAVALTGTASKLTF", "CAVALTGTASKLTF", "CAVNSGGSNYKLTF"],
                   "v_a_gene": ["TRAV39*01", "TRAV39*01", "TRAV12-2*01"],
                   "cdr3_b_aa": ["CASSPGTSGSKGARDEQYF", "CASSPGTSGSKGAREEQYF", "CASSQRELSSSGNTIYF"],
                   "v_b_gene": ["TRBV3-1*01", "TRBV3-1*01", "TRBV23-1*01"], "count": [1, 1, 1]})
tr = TCRrep(cell_df=df, organism="human", chains=["alpha", "beta"], db_file="alphabeta_gammadelta_db.tsv")
assert tr.pw_beta[0, 1] < tr.pw_beta[0, 2]
import olga.load_model  # noqa: F401
print("tcrdist3 and OLGA work")
EOF
echo "Done. Run step 13b with: conda run -n ${ENV_NAME} python scripts/13b_tcr_specificity.py ..."
echo "(pipeline/run_tcr_specificity.slurm does this and sets the library path tcrdist3 needs)"
