#!/usr/bin/env bash
#SBATCH --job-name=07_summary
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=logs/07_summary_%j.log
# -----------------------------------------------------------------------------
# Step 7 — collect every step into tidy tables, then run the statistics and
# figures in R (analysis/run_analysis.R). Re-run any time:  sbatch workflow/07_summarise.sbatch
# R packages: conda env from envs/r-analysis.yml  (conda env create -f envs/r-analysis.yml)
# -----------------------------------------------------------------------------
source "${SLURM_SUBMIT_DIR}/workflow/common.sh"
python3 "${REPO}/bin/summarise_results.py" --results "$OUT_DIR" --metadata "$METADATA"

if command -v conda >/dev/null 2>&1 && conda env list | grep -q '^soil-meta-r '; then
  eval "$(conda shell.bash hook)"; conda activate soil-meta-r
fi
Rscript "${REPO}/analysis/run_analysis.R" --results "$OUT_DIR" --metadata "$METADATA"
