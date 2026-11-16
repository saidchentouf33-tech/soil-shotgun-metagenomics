# Shared setup sourced by every workflow/*.sbatch script.
set -euo pipefail
REPO="${REPO_DIR_OVERRIDE:-${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}}"
source "${REPO}/config/project.env"
REPO_DIR="${REPO}"
for m in ${MODULES_TO_LOAD:-}; do module load "$m" 2>/dev/null || true; done

SHEETS="${OUT_DIR}/sheets"
LOGS="${OUT_DIR}/logs"
PARAMS_USED="${OUT_DIR}/params_used"
mkdir -p "${OUT_DIR}" "${WORK_DIR}" "${SHEETS}" "${LOGS}" "${PARAMS_USED}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

log() { printf '[%s] %s\n' "$(date -u +%FT%TZ)" "$*"; }

# Run a command inside a pinned container with the data, results and DB folders mounted.
run_in() { local img="$1"; shift; apptainer exec -B "${RAW_DIR}" -B "${OUT_DIR}" -B "${DB_DIR}" -B "${WORK_DIR}" "$img" "$@"; }

# Line N (1-based, header excluded) of sheets/samples.tsv -> SAMPLE RUN R1 R2
array_row() {
  local n="$1"
  read -r SAMPLE RUN R1 R2 < <(awk -F'\t' -v n="$((n + 1))" 'NR==n{print $1, $2, $3, $4}' "${SHEETS}/samples.tsv")
  [[ -n "${SAMPLE:-}" ]] || { echo "no row $n in ${SHEETS}/samples.tsv" >&2; exit 1; }
}

nextflow_bin() {
  if command -v nextflow >/dev/null 2>&1; then echo nextflow
  elif [[ -x "${REPO}/bin/nextflow" ]]; then echo "${REPO}/bin/nextflow"
  else echo "ERROR: nextflow not found; run: bash bin/install_nextflow.sh" >&2; exit 1; fi
}
