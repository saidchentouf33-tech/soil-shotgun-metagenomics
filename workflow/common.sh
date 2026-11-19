# Shared setup sourced by every workflow/*.sbatch script.
# Works under SLURM (HPC) and on a single Linux computer (LOCAL_MODE=1, set by run_local.sh).
set -euo pipefail
REPO="${REPO_DIR_OVERRIDE:-${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}}"
source "${REPO}/config/project.env"
if [[ "${LOCAL_MODE:-0}" == "1" ]]; then
  source "${REPO}/config/local.env"
  source "${REPO}/bin/local_resources.sh"
fi
REPO_DIR="${REPO}"
if command -v module >/dev/null 2>&1; then
  for m in ${MODULES_TO_LOAD:-}; do module load "$m" 2>/dev/null || true; done
fi
source "${REPO}/bin/hpc_env.sh"          # Java 17 + Python from conda, if NF_CONDA_ENV is set
source "${REPO}/workflow/container.sh"
source "${REPO}/workflow/requeue.sh"      # run_with_requeue: survive a short max walltime

SHEETS="${OUT_DIR}/sheets"
LOGS="${OUT_DIR}/logs"
PARAMS_USED="${OUT_DIR}/params_used"
mkdir -p "${OUT_DIR}" "${WORK_DIR}" "${SHEETS}" "${LOGS}" "${PARAMS_USED}"
THREADS="${SLURM_CPUS_PER_TASK:-${MAX_CPUS:-8}}"

# Nextflow: SLURM config on the HPC, local config on a workstation
NF_CONFIG="${NF_CONFIG:-${REPO}/conf/slurm.config}"
NF_PROFILE="${NF_PROFILE:-$(nf_container_profile)}"
# Kaiju database whose per-read output gives the domain of N/P reads (step 8)
KAIJU_DB_NAME="${KAIJU_DB_NAME:-${KAIJU_DB:-nr_euk}}"

log() { printf '[%s] %s\n' "$(date -u +%FT%TZ)" "$*"; }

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

# Each pipeline gets its own launch folder, so '-resume' always finds the cache of
# THAT pipeline (Nextflow resumes the last run started in the current folder).
nf_launch_dir() { local d="${WORK_DIR}/launch/$1"; mkdir -p "$d"; echo "$d"; }
