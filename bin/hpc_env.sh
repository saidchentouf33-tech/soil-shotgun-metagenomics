# Activates the conda environment with Java 17 + Python 3 (envs/hpc-tools.yml)
# when NF_CONDA_ENV is set. Sourced by workflow/common.sh, run_pipeline.sh and
# bin/install_nextflow.sh. Does nothing if the environment does not exist.
activate_hpc_tools() {
  [[ -n "${NF_CONDA_ENV:-}" ]] || return 0
  local conda_bin=""
  if [[ -n "${CONDA_BASE:-}" && -x "${CONDA_BASE}/bin/conda" ]]; then conda_bin="${CONDA_BASE}/bin/conda"
  elif command -v conda >/dev/null 2>&1; then conda_bin="$(command -v conda)"
  else return 0; fi
  local had_u=0; [[ $- == *u* ]] && had_u=1; set +u
  eval "$("$conda_bin" shell.bash hook 2>/dev/null)"
  if conda env list 2>/dev/null | awk '{print $1}' | grep -qx "${NF_CONDA_ENV}"; then
    conda activate "${NF_CONDA_ENV}"
  else
    echo "NOTE: conda env '${NF_CONDA_ENV}' not found (create it: conda env create -f envs/hpc-tools.yml)" >&2
  fi
  [[ $had_u -eq 1 ]] && set -u
  return 0
}
activate_hpc_tools
