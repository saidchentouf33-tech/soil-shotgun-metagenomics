#!/usr/bin/env bash
#SBATCH --job-name=db_download
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/db_download_%j.log
#SBATCH --signal=B:USR1@900
#SBATCH --requeue
#SBATCH --open-mode=append
# -----------------------------------------------------------------------------
# Submit database downloads as a batch job (node needs internet access).
#   sbatch --partition=<transfer_partition> db/submit_download.sbatch all
#   sbatch db/submit_download.sbatch hostindex   # after 'hosts'; needs ~80 GB RAM
# Modules are resumable. Near the time limit the job re-queues itself (workflow/requeue.sh)
# and continues; you can also simply re-submit the same command.
# -----------------------------------------------------------------------------
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
source workflow/requeue.sh
run_with_requeue bash db/download_databases.sh "${@:-all}"
