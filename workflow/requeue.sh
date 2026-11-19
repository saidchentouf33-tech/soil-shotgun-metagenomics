# Lets a long job continue past the cluster's maximum walltime (Toubkal: 36 h).
#   run_with_requeue <command> [args...]
# The job must be submitted with:  --signal=B:USR1@900 --requeue --open-mode=append
# (the launchers' #SBATCH lines add them). About 15 min before the time limit SLURM
# sends USR1: the command is stopped cleanly and the job is put back in the queue
# with the SAME job ID, so dependent jobs keep waiting. On restart the script runs
# again: Nextflow continues with -resume, downloads continue with wget -c.
# Tasks still running at that moment are restarted; finished tasks are kept.
# Outside SLURM (or with NF_MAX_REQUEUE=0) the command simply runs.
_RQ_PID=""
_rq_on_usr1() {
  local n="${SLURM_RESTART_COUNT:-0}" max="${NF_MAX_REQUEUE:-10}"
  echo "[requeue] time limit near: stopping the running command"
  kill -TERM "$_RQ_PID" 2>/dev/null || true
  wait "$_RQ_PID" 2>/dev/null || true
  if [[ "$n" -lt "$max" ]]; then
    echo "[requeue] re-queueing job ${SLURM_JOB_ID} (restart $((n + 1)) of ${max})"
    scontrol requeue "${SLURM_JOB_ID}"
    exit 0
  fi
  echo "[requeue] NF_MAX_REQUEUE=${max} reached; not re-queueing. Submit the step again to continue." >&2
  exit 1
}
run_with_requeue() {
  if [[ -z "${SLURM_JOB_ID:-}" || "${LOCAL_MODE:-0}" == "1" || "${NF_MAX_REQUEUE:-10}" == "0" ]]; then
    "$@"; return
  fi
  echo "[requeue] job ${SLURM_JOB_ID}, start $(( ${SLURM_RESTART_COUNT:-0} + 1 ))"
  "$@" &
  _RQ_PID=$!
  trap _rq_on_usr1 USR1
  local rc=0
  wait "$_RQ_PID" || rc=$?
  trap - USR1
  return $rc
}
