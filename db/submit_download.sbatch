#!/usr/bin/env bash
#SBATCH --job-name=db_download
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/db_download_%j.log
# -----------------------------------------------------------------------------
# Submit database downloads as a batch job (node needs internet access).
#   sbatch --partition=<transfer_partition> db/submit_download.sbatch all
#   sbatch db/submit_download.sbatch hostindex   # after 'hosts'; needs ~80 GB RAM
# Modules are resumable: re-submit the same command if the job hits its time limit.
# -----------------------------------------------------------------------------
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
bash db/download_databases.sh "${@:-all}"
