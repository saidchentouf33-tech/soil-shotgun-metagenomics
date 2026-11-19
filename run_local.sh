#!/usr/bin/env bash
# =============================================================================
# Run the whole workflow on ONE Linux computer, sample by sample (no SLURM).
# Settings: config/local.env (paths) — resources and databases are detected.
#
#   bash run_local.sh check                  # computer, databases that fit, disk, software
#   bash run_local.sh setup                  # install the pinned Nextflow into bin/
#   bash run_local.sh databases [modules]    # download databases for this computer (default: all)
#   bash run_local.sh sheets                 # find the FASTQ files, write sample sheets
#   bash run_local.sh sample <ID>            # process one sample (all per-sample steps)
#   bash run_local.sh samples [N]            # process the next N unfinished samples (default: all)
#   bash run_local.sh status                 # which sample/step is done
#   bash run_local.sh final                  # after all samples: merged tables, sylph, MAG catalogue,
#                                            #   N/P genomes, functional screening, statistics
#   add --dry-run to print what would run.
#
# Per-sample steps (LOCAL_SAMPLE_STEPS in config/local.env, default "0 1 3 6 8 4"):
#   0 FASTQ check | 1 taxprofiler (QC, human removal, Kraken2/Bracken, Kaiju, MetaPhlAn, Nonpareil)
#   3 human + wheat mapping | 6 HUMAnN | 8 N/P genes in reads | 4 assembly + binning (nf-core/mag)
# Final steps (LOCAL_FINAL_STEPS, default "1 4 2 6b 9 5 7"):
#   1/4 re-run taxprofiler/mag on ALL samples with -resume: finished samples are taken from the
#       cache, only the merged tables (and GTDB-Tk) are computed
#   2 sylph | 6b HUMAnN join | 9 N/P in bacterial MAGs | 5 funcscan | 7 summary + R statistics
# Every finished step leaves a flag in OUT_DIR/local_status; re-running skips it,
# so you can stop at any time (Ctrl-C, power cut) and start the same command again.
# =============================================================================
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$REPO"
export LOCAL_MODE=1 SLURM_SUBMIT_DIR="$REPO"
unset SLURM_ARRAY_TASK_ID SLURM_CPUS_PER_TASK
source config/project.env
source config/local.env
source bin/local_resources.sh
source workflow/container.sh

DRY=0; ARGS=()
for a in "$@"; do [[ "$a" == "--dry-run" ]] && DRY=1 || ARGS+=("$a"); done
set -- "${ARGS[@]+"${ARGS[@]}"}"
CMD="${1:-help}"; shift || true

STATUS="${OUT_DIR}/local_status"
SHEETS="${OUT_DIR}/sheets"
LOGDIR="${REPO}/logs/local"
LOCAL_SAMPLE_STEPS="${LOCAL_SAMPLE_STEPS:-0 1 3 6 8 4}"
LOCAL_FINAL_STEPS="${LOCAL_FINAL_STEPS:-1 4 2 6b 9 5 7}"
export RUN_INTERPROSCAN="${RUN_INTERPROSCAN:-false}"   # InterProScan needs a ~100 GB database: off locally
for _v in REPO RAW_DIR OUT_DIR WORK_DIR DB_DIR METADATA; do
  if [[ "${!_v}" == *[[:space:]]* ]]; then
    echo "ERROR: $_v contains a space: '${!_v}'" >&2
    echo "  Nextflow and several tools break on spaces. Rename the folder, e.g.:" >&2
    echo "    mv \"\$HOME/Documents/SAID WORK\" \"\$HOME/Documents/SAID_WORK\"" >&2
    echo "  (or set PROJECT_ROOT / the paths in config/local.env to a folder without spaces)" >&2
    exit 1
  fi
done
mkdir -p "$LOGDIR"

say(){ printf '[%s] %s\n' "$(date +%F' '%T)" "$*"; }
die() { echo "ERROR: $*" >&2; exit 1; }
gb()  { df -BG --output=avail "$1" 2>/dev/null | tail -1 | tr -dc '0-9'; }

# run_step <sample|_final> <step> <command...>   -> log + done flag
run_step() {
  local who="$1" step="$2"; shift 2
  local flag="${STATUS}/${who}.${step}.done" lg="${LOGDIR}/${who}.${step}.log"
  if [[ -f "$flag" ]]; then say "skip ${who} step ${step} (done)"; return 0; fi
  if [[ $DRY -eq 1 ]]; then echo "  [dry-run] ${who} step ${step}: $*"; return 0; fi
  mkdir -p "$STATUS"
  say "START ${who} step ${step}   (log: ${lg})"
  local t0=$SECONDS
  if "$@" >> "$lg" 2>&1; then
    touch "$flag"; say "DONE  ${who} step ${step} in $(( (SECONDS - t0) / 60 )) min"
  else
    say "FAILED ${who} step ${step} — see ${lg} (last lines below)"; tail -n 25 "$lg" >&2; exit 1
  fi
}

need_sheets() { [[ -s "${SHEETS}/samples.tsv" ]] || die "no sample sheets yet — run: bash run_local.sh sheets"; }
sample_list() { cut -f1 "${SHEETS}/samples.tsv" | tail -n +2 | sort -u; }
sample_index() { sample_list | grep -nxF "$1" | cut -d: -f1; }
sample_rows() { awk -F'\t' -v s="$1" 'NR>1 && $1==s {print NR-1}' "${SHEETS}/samples.tsv"; }
sample_sheet() {  # <csv> <sample> <out>
  { head -1 "$1"; awk -F',' -v s="$2" 'NR>1 && $1==s' "$1"; } > "$3"
}
sample_done() { local s="$1" st; for st in $LOCAL_SAMPLE_STEPS; do [[ -f "${STATUS}/${s}.${st}.done" ]] || return 1; done; }

# ------------------------------------------------------------------------------------
cmd_check() {
  echo "=== Computer ==="
  echo "CPUs: $(nproc)   RAM: ${LOCAL_RAM_TOTAL_GB} GB   (workflow uses ${MAX_CPUS} CPUs, ${LOCAL_MEMORY_GB} GB)"
  echo
  echo "=== Database tier: ${DB_TIER} ==="
  case "$DB_TIER" in
    full)      echo "Same databases as the HPC set-up (Kraken2 core_nt, Kaiju nr_euk). Disk for databases ≈ 760 GB." ;;
    large)     echo "Kraken2 PlusPFP (RefSeq incl. plants, fungi, human) + Kaiju nr_euk. Disk ≈ 710 GB." ;;
    medium)    echo "Kraken2 PlusPFP-16 + Kaiju proGenomes3 (+ Kaiju fungi). Disk ≈ 400 GB." ;;
    small)     echo "Kraken2 PlusPFP-16 + Kaiju RefSeq-ref (+ Kaiju fungi); no GTDB-Tk. Disk ≈ 220 GB."
               echo "sylph (GTDB r232 + 40k soil MAGs + fungi + viruses) works at full power on any tier." ;;
    too_small) echo "Less than 60 GB RAM: Kaiju (needed for bacterial N/P attribution) does not fit."
               echo "Use a computer with >= 64 GB RAM, or set KAIJU_DB yourself at your own risk." ;;
  esac
  echo "  KRAKEN2_DB=${KRAKEN2_DB}  (from disk instead of RAM: $([[ $KRAKEN2_MMAP == 1 ]] && echo yes || echo no))"
  echo "  KAIJU_DB=${KAIJU_DB}   RUN_GTDBTK=${RUN_GTDBTK}   human+wheat index part: ${HOSTINDEX_PART}"
  echo "  Keep this tier for ALL samples so they stay comparable (written to params_used/)."
  echo
  echo "=== Disk (free) ==="
  local d
  for d in DB_DIR OUT_DIR WORK_DIR RAW_DIR; do
    local p="${!d}" q="${!d}"; while [[ ! -d "$q" && "$q" != "/" ]]; do q="$(dirname "$q")"; done
    printf '  %-9s %-45s %s GB free%s\n' "$d" "$p" "$(gb "$q")" "$([[ -d $p ]] || echo '  (not created yet)')"
  done
  if [[ -d "$RAW_DIR" ]]; then
    local raw; raw=$(du -sBG "$RAW_DIR" 2>/dev/null | cut -f1 | tr -dc '0-9')
    echo "  raw FASTQ: ${raw} GB -> plan ~$(( raw * 6 + 50 )) GB for results and ~$(( raw * 3 / 49 + 40 )) GB working space per sample"
  fi
  echo
  echo "=== Software ==="
  local ok=1 t
  for t in java python3 wget unzip curl; do
    if command -v "$t" >/dev/null; then printf '  %-12s ok\n' "$t"; else printf '  %-12s MISSING\n' "$t"; ok=0; fi
  done
  if command -v java >/dev/null; then
    local jv; jv=$(java -version 2>&1 | awk -F'"' '/version/{split($2,a,"."); print a[1]}')
    [[ "${jv:-0}" -ge 17 ]] 2>/dev/null && echo "  java version $jv ok" || { echo "  java version ${jv:-?}: need 17 or newer"; ok=0; }
  fi
  if [[ "$CONTAINER_ENGINE" == none ]]; then echo "  container    MISSING (install Docker or Apptainer, see docs/LOCAL.md)"; ok=0
  elif [[ "$CONTAINER_ENGINE" == docker ]] && ! docker info >/dev/null 2>&1; then
    echo "  docker       installed but not usable by $USER (sudo usermod -aG docker $USER, then log out/in)"; ok=0
  else echo "  container    ${CONTAINER_ENGINE} ok"; fi
  if command -v nextflow >/dev/null || [[ -x bin/nextflow ]]; then echo "  nextflow     ok"; else echo "  nextflow     missing -> bash run_local.sh setup"; ok=0; fi
  command -v Rscript >/dev/null && echo "  Rscript      ok" || echo "  Rscript      missing (only for the final statistics; see envs/r-analysis.yml)"
  echo
  [[ $ok -eq 1 ]] && echo "Ready." || echo "Fix the MISSING items above, then run this check again."
}

cmd_sheets() {
  [[ -d "$RAW_DIR" ]] || die "RAW_DIR=$RAW_DIR does not exist (edit config/local.env)"
  python3 bin/make_samplesheets.py --raw-dir "$RAW_DIR" --outdir "$SHEETS" --metadata "$METADATA"
  echo "Samples: $(sample_list | wc -l)"
}

cmd_sample() {
  local s="$1"; need_sheets
  [[ -n "$(sample_index "$s")" ]] || die "sample '$s' not in ${SHEETS}/samples.tsv (bash run_local.sh status lists them)"
  [[ -s "${DB_DIR}/taxprofiler_databases.csv" ]] || die "databases not ready — run: bash run_local.sh databases"
  local idx; idx=$(sample_index "$s")
  local ps="${SHEETS}/per_sample"; mkdir -p "$ps"
  sample_sheet "${SHEETS}/taxprofiler_samplesheet.csv" "$s" "${ps}/${s}.taxprofiler.csv"
  sample_sheet "${SHEETS}/mag_samplesheet.csv" "$s" "${ps}/${s}.mag.csv"
  say "=== sample ${s} ($(sample_rows "$s" | wc -l) run(s)) ==="
  local st r
  for st in $LOCAL_SAMPLE_STEPS; do
    case "$st" in
      0) for r in $(sample_rows "$s"); do
           run_step "$s" "0_run${r}" env SLURM_ARRAY_TASK_ID="$r" bash workflow/00_check_fastq.sbatch
         done ;;
      1) run_step "$s" 1 env TP_SHEET="${ps}/${s}.taxprofiler.csv" bash workflow/01_taxprofiler.sbatch ;;
      3) for r in $(sample_rows "$s"); do
           run_step "$s" "3_run${r}" env SLURM_ARRAY_TASK_ID="$r" bash workflow/03_host_plant_quant.sbatch
         done ;;
      6) run_step "$s" 6 env SLURM_ARRAY_TASK_ID="$idx" bash workflow/06_humann.sbatch ;;
      8) run_step "$s" 8 env SLURM_ARRAY_TASK_ID="$idx" bash workflow/08_np_genes_reads.sbatch ;;
      4) run_step "$s" 4 env MAG_SHEET="${ps}/${s}.mag.csv" MAG_SKIP_GTDBTK=true bash workflow/04_mag.sbatch ;;
      *) die "unknown per-sample step '$st' in LOCAL_SAMPLE_STEPS" ;;
    esac
  done
  # steps that loop over runs: mark the step as a whole
  for st in 0 3; do
    [[ " $LOCAL_SAMPLE_STEPS " == *" $st "* && $DRY -eq 0 ]] || continue
    local all=1; for r in $(sample_rows "$s"); do [[ -f "${STATUS}/${s}.${st}_run${r}.done" ]] || all=0; done
    [[ $all -eq 1 ]] && touch "${STATUS}/${s}.${st}.done"
  done
  say "=== sample ${s} finished ==="
}

cmd_samples() {
  need_sheets
  local n="${1:-0}" done_n=0 s
  for s in $(sample_list); do
    sample_done "$s" && continue
    cmd_sample "$s"; done_n=$((done_n + 1))
    [[ "$n" -gt 0 && "$done_n" -ge "$n" ]] && break
  done
  say "processed ${done_n} sample(s); $(cmd_status | grep -c ' complete$' || true) of $(sample_list | wc -l) complete"
}

cmd_status() {
  need_sheets
  local s st line
  printf '%-30s' sample; for st in $LOCAL_SAMPLE_STEPS; do printf '%4s' "$st"; done; echo
  for s in $(sample_list); do
    line=$(printf '%-30s' "$s")
    for st in $LOCAL_SAMPLE_STEPS; do
      if [[ -f "${STATUS}/${s}.${st}.done" ]]; then line+=$(printf '%4s' ok); else line+=$(printf '%4s' .); fi
    done
    sample_done "$s" && line+="  complete"
    echo "$line"
  done
  local f; printf 'final:'; for f in $LOCAL_FINAL_STEPS; do [[ -f "${STATUS}/_final.${f}.done" ]] && printf ' %s=ok' "$f" || printf ' %s=.' "$f"; done; echo
}

cmd_final() {
  need_sheets
  local s missing=()
  for s in $(sample_list); do sample_done "$s" || missing+=("$s"); done
  if [[ ${#missing[@]} -gt 0 && "${1:-}" != "--partial" ]]; then
    die "${#missing[@]} sample(s) not finished: ${missing[*]:0:5}... — run 'bash run_local.sh samples' (or 'final --partial' to summarise what is done)"
  fi
  # final steps are recomputed each time 'final' runs (they depend on the set of samples)
  [[ $DRY -eq 1 ]] || rm -f "${STATUS}"/_final.*.done
  local st
  for st in $LOCAL_FINAL_STEPS; do
    case "$st" in
      1)  run_step _final 1 bash workflow/01_taxprofiler.sbatch ;;
      4)  local skip=true; [[ "$RUN_GTDBTK" == true ]] && skip=false
          run_step _final 4 env MAG_SKIP_GTDBTK="$skip" bash workflow/04_mag.sbatch ;;
      2)  run_step _final 2 bash workflow/02_sylph.sbatch ;;
      6b) run_step _final 6b bash workflow/06b_humann_join.sh ;;
      9)  run_step _final 9a bash workflow/09_np_mags.sbatch prepare
          local i=0
          for s in $(sample_list); do
            i=$((i + 1)); run_step _final "9b_${s}" env SLURM_ARRAY_TASK_ID="$i" bash workflow/09_np_mags.sbatch abundance
          done
          [[ $DRY -eq 1 ]] || touch "${STATUS}/_final.9.done" ;;
      5)  run_step _final 5 bash workflow/05_funcscan.sbatch ;;
      7)  run_step _final 7 bash workflow/07_summarise.sbatch ;;
      *)  die "unknown final step '$st'" ;;
    esac
  done
  say "final steps done — tables, figures and statistics in ${OUT_DIR}/07_summary"
}

record_settings() {
  [[ "$DB_TIER" != too_small ]] || die "this computer has ${LOCAL_RAM_TOTAL_GB} GB RAM: too little for Kaiju (see: bash run_local.sh check)"
  [[ $DRY -eq 1 ]] && return
  mkdir -p "${OUT_DIR}/params_used"
  local f="${OUT_DIR}/params_used/local_tier.txt"
  local now="DB_TIER=${DB_TIER} KRAKEN2_DB=${KRAKEN2_DB} KAIJU_DB=${KAIJU_DB} RUN_GTDBTK=${RUN_GTDBTK} MAG_BINNING_MODE=${MAG_BINNING_MODE}"
  if [[ -s "$f" ]] && ! grep -qxF "$now" "$f"; then
    die "database settings changed since the first sample:
  before: $(cat "$f")
  now:    ${now}
Mixing databases makes samples incomparable. Restore the old settings in config/local.env
(or delete $f if you really restart every sample from scratch)."
  fi
  echo "$now" > "$f"
}

case "$CMD" in
  check)     cmd_check ;;
  setup)     bash bin/install_nextflow.sh ;;
  databases) [[ "$DB_TIER" != too_small ]] || die "not enough RAM for any tier (see: bash run_local.sh check)"
             say "database tier ${DB_TIER}: Kraken2 ${KRAKEN2_DB}, Kaiju ${KAIJU_DB}, GTDB-Tk ${RUN_GTDBTK}"
             [[ $DRY -eq 1 ]] && exit 0
             bash db/download_databases.sh "${@:-all}" 2>&1 | tee -a "${LOGDIR}/databases.log" ;;
  sheets)    cmd_sheets ;;
  sample)    [[ -n "${1:-}" ]] || die "usage: bash run_local.sh sample <ID>"; record_settings; cmd_sample "$1" ;;
  samples)   record_settings; cmd_samples "${1:-0}" ;;
  status)    cmd_status ;;
  final)     record_settings; cmd_final "${1:-}" ;;
  help|-h|--help) sed -n '2,27p' "$0" ;;
  *) die "unknown command '$CMD' (bash run_local.sh help)" ;;
esac
