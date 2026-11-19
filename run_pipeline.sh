#!/usr/bin/env bash
# =============================================================================
# One-command launcher: builds the sample sheets and submits every step to SLURM
# with the right dependencies.
#
#   bash run_pipeline.sh                 # all steps
#   bash run_pipeline.sh 0 1 2           # selected steps only
#   bash run_pipeline.sh --dry-run       # print the sbatch commands, submit nothing
#
# Steps
#   0  FASTQ integrity + stats             (array, per run)
#   1  nf-core/taxprofiler                 (QC, human removal, Kraken2/Bracken, Kaiju, MetaPhlAn, Nonpareil)
#   2  sylph                               (GTDB r232, soil MAGs, fungi, eukaryotic MAGs, viruses)       after 1
#   3  human + wheat competitive mapping   (array, per run)
#   4  nf-core/mag                         (assembly, binning, MAG QC/taxonomy, viruses)
#   5  nf-core/funcscan                    (CAZymes, ARGs, BGCs, protein domains)                        after 4
#   6  HUMAnN 3.9                          (array, per sample) + join                                    after 1
#   8  N/P cycling genes in reads          (array, per sample: NCycDB, PCycDB, by domain)               after 1
#   9  N/P pathways in bacterial MAGs      (dRep catalogue, NCycDB/PCycDB/KOfam; CoverM per sample)      after 4 (+1)
#   7  summary tables + R statistics       (after everything, incl. 8 and 9)
# =============================================================================
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$REPO"
source config/project.env
source bin/hpc_env.sh            # Java 17 + Python 3 from conda (NF_CONDA_ENV), if set
mkdir -p logs

DRY=0; STEPS=()
for a in "$@"; do [[ "$a" == "--dry-run" ]] && DRY=1 || STEPS+=("$a"); done
[[ ${#STEPS[@]} -gt 0 ]] || STEPS=(0 1 2 3 4 5 6 7 8 9)
want() { local s; for s in "${STEPS[@]}"; do [[ "$s" == "$1" ]] && return 0; done; return 1; }

# --- sanity checks of config/project.env ---------------------------------------------
for v in RAW_DIR OUT_DIR WORK_DIR DB_DIR; do
  [[ "${!v}" == *"<"* || "${!v}" == *CHANGE_ME* ]] && { echo "ERROR: set ${v} in config/project.env (now: ${!v})" >&2; exit 1; }
done
if [[ "${SLURM_ACCOUNT_REQUIRED:-false}" == "true" && ( -z "${SLURM_ACCOUNT}" || "${SLURM_ACCOUNT}" == *CHANGE_ME* ) ]]; then
  echo "ERROR: set SLURM_ACCOUNT in config/project.env (see: mybalance)" >&2; exit 1
fi

SB=(sbatch --parsable --partition="${SLURM_PARTITION}")
[[ -n "${SLURM_ACCOUNT}" ]] && SB+=(--account="${SLURM_ACCOUNT}")

# Walltime in minutes from D-HH:MM:SS, HH:MM:SS or MM
to_min() {
  local t="$1" d=0 h m s
  [[ "$t" == *-* ]] && { d="${t%%-*}"; t="${t#*-}"; }
  IFS=: read -r h m s <<< "$t"
  if [[ -n "${s:-}" ]]; then echo $(( d*1440 + 10#$h*60 + 10#$m ))
  elif [[ -n "${m:-}" ]]; then echo $(( d*1440 + 10#$h*60 + 10#$m ))
  else echo $(( d*1440 + 10#$h )); fi
}
submit() {  # submit <dependency-or-empty> [sbatch options...] <script|--wrap=...> [script args...]
  local dep="$1"; shift
  local opts=() rest=() a t="" script=""
  while [[ $# -gt 0 && "$1" == -* ]]; do opts+=("$1"); [[ "$1" == --time=* ]] && t="${1#--time=}"; shift; done
  rest=("$@"); script="${rest[0]:-}"
  local has_qos=0; for q in "${opts[@]}"; do [[ "$q" == --qos=* ]] && has_qos=1; done
  if [[ $has_qos -eq 0 && -z "$t" && -f "$script" ]]; then
    t=$(sed -n 's/^#SBATCH --time=\([^ ]*\).*/\1/p' "$script" | head -1)
  fi
  # cap at the cluster's maximum walltime; long Nextflow/download jobs re-queue themselves
  if [[ -n "${SLURM_MAX_WALLTIME:-}" && -n "$t" ]] && (( $(to_min "$t") > $(to_min "$SLURM_MAX_WALLTIME") )); then
    opts+=(--time="${SLURM_MAX_WALLTIME}")
  fi
  local cmd=("${SB[@]}")
  [[ -n "$dep" ]] && cmd+=(--dependency="afterok:${dep}")
  cmd+=("${opts[@]}" "${rest[@]}")
  if [[ $DRY -eq 1 ]]; then echo "${cmd[*]}" >&2; echo "DRY$RANDOM"; else "${cmd[@]}"; fi
}

# --- databases as a batch job:  bash run_pipeline.sh databases [modules...] ------------
if [[ "${STEPS[0]:-}" == "databases" ]]; then
  if [[ ${#STEPS[@]} -gt 1 ]]; then
    J=$(submit "" --partition="${SLURM_DOWNLOAD_PARTITION:-$SLURM_PARTITION}" db/submit_download.sbatch "${STEPS[@]:1}") && echo "database download job: $J (log: logs/db_download_${J}.log)"
  else   # everything, then the human+wheat minimap2 index once the genomes are there
    J=$(submit "" --partition="${SLURM_DOWNLOAD_PARTITION:-$SLURM_PARTITION}" db/submit_download.sbatch all)        && echo "database download job: $J (log: logs/db_download_${J}.log)"
    J2=$(submit "$J" --partition="${SLURM_DOWNLOAD_PARTITION:-$SLURM_PARTITION}" db/submit_download.sbatch hostindex) && echo "host index job:        $J2 (starts after $J)"
  fi
  exit 0
fi

# --- sample sheets ------------------------------------------------------------------
python3 bin/make_samplesheets.py --raw-dir "$RAW_DIR" --outdir "${OUT_DIR}/sheets" --metadata "$METADATA"
[[ -s "$METADATA" ]] || echo "WARNING: $METADATA missing — MAG binning groups and statistics need the 'treatment' column." >&2
NRUN=$(( $(wc -l < "${OUT_DIR}/sheets/samples.tsv") - 1 ))
NSAMPLE=$(cut -f1 "${OUT_DIR}/sheets/samples.tsv" | tail -n +2 | sort -u | wc -l)
echo "Submitting for ${NSAMPLE} samples / ${NRUN} runs"

HEAD=(); [[ -n "${SLURM_QOS_HEAD:-}" ]] && HEAD=(--qos="${SLURM_QOS_HEAD}")   # Nextflow head jobs
J0=""; J1=""; J2=""; J3=""; J4=""; J5=""; J6=""; J6b=""
want 0 && J0=$(submit "" --array=1-"${NRUN}" workflow/00_check_fastq.sbatch)            && echo "step 0: $J0"
want 1 && J1=$(submit "$J0" "${HEAD[@]}" workflow/01_taxprofiler.sbatch)                              && echo "step 1: $J1"
want 2 && J2=$(submit "$J1" workflow/02_sylph.sbatch)                                    && echo "step 2: $J2"
want 3 && J3=$(submit "$J0" --array=1-"${NRUN}" workflow/03_host_plant_quant.sbatch)    && echo "step 3: $J3"
want 4 && J4=$(submit "$J0" "${HEAD[@]}" workflow/04_mag.sbatch)                                      && echo "step 4: $J4"
want 5 && J5=$(submit "$J4" "${HEAD[@]}" workflow/05_funcscan.sbatch)                                 && echo "step 5: $J5"
if want 6; then
  J6=$(submit "$J1" --array=1-"${NSAMPLE}" workflow/06_humann.sbatch)                    && echo "step 6: $J6"
  J6b=$(submit "$J6" --cpus-per-task=4 --mem=32G --time=12:00:00 --job-name=06b_join \
        --output=logs/06b_join_%j.log --wrap="bash workflow/06b_humann_join.sh")         && echo "step 6b: $J6b"
fi
J8=""; J9a=""; J9b=""
want 8 && J8=$(submit "$J1" --array=1-"${NSAMPLE}" workflow/08_np_genes_reads.sbatch)  && echo "step 8: $J8"
if want 9; then
  J9a=$(submit "$J4" workflow/09_np_mags.sbatch prepare)                                 && echo "step 9a: $J9a"
  dep9=$(echo "${J9a}${J1:+:$J1}" | sed 's/^://')
  J9b=$(submit "$dep9" --array=1-"${NSAMPLE}" --mem=64G workflow/09_np_mags.sbatch abundance) && echo "step 9b: $J9b"
fi
if want 7; then
  deps=$(echo "${J1}${J2:+:$J2}${J3:+:$J3}${J4:+:$J4}${J5:+:$J5}${J6b:+:$J6b}${J8:+:$J8}${J9b:+:$J9b}" | sed 's/^://')
  J7=$(submit "$deps" workflow/07_summarise.sbatch)                                      && echo "step 7: $J7"
fi
echo "Monitor with: squeue -u $USER   |  logs in ${REPO}/logs and ${OUT_DIR}/*/pipeline_info"
