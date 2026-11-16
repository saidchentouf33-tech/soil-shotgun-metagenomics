#!/usr/bin/env bash
#SBATCH --job-name=06_humann
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=72:00:00
#SBATCH --output=logs/06_humann_%A_%a.log
# -----------------------------------------------------------------------------
# Step 6 — HUMAnN 3.9 read-based functional profiling (SLURM array, one task per
# SAMPLE; uses QC'd human-free reads from step 1).
# Output per sample: UniRef90 gene families, MetaCyc pathway abundance/coverage.
# In soil most reads go to the translated (DIAMOND vs UniRef90) search — slow
# but it is where the signal is; expect 30–60 % of reads mapped.
# Array size = number of SAMPLES (lines of sheets/samples_merged.txt).
# After all tasks: bash workflow/06b_humann_join.sh
# -----------------------------------------------------------------------------
source "${SLURM_SUBMIT_DIR}/workflow/common.sh"
IN="${OUT_DIR}/01_taxprofiler/analysis_ready_fastqs"
OUT="${OUT_DIR}/06_humann"; mkdir -p "$OUT"
LIST="${SHEETS}/samples_merged.txt"
cut -f1 "${SHEETS}/samples.tsv" | tail -n +2 | sort -u > "$LIST"
SAMPLE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
[[ -n "$SAMPLE" ]] || { echo "no sample for task ${SLURM_ARRAY_TASK_ID}" >&2; exit 1; }

mapfile -t FILES < <(find "$IN" -type f -regextype posix-extended -regex ".*/${SAMPLE}[_.][^/]*\.f(ast)?q\.gz" | sort)
[[ ${#FILES[@]} -ge 1 ]] || { echo "no analysis-ready reads for $SAMPLE in $IN" >&2; exit 1; }
TMP="${WORK_DIR}/humann_tmp/${SAMPLE}"; mkdir -p "$TMP"
cat "${FILES[@]}" > "${TMP}/${SAMPLE}.fastq.gz"     # HUMAnN treats mates as independent reads

MPA_INDEX=$(cat "${DB_DIR}/metaphlan/mpa_latest")
log "HUMAnN on ${SAMPLE} (${#FILES[@]} files)"
run_in "$C_HUMANN" humann \
  --input "${TMP}/${SAMPLE}.fastq.gz" \
  --output "${OUT}/${SAMPLE}" \
  --output-basename "${SAMPLE}" \
  --threads "$THREADS" \
  --nucleotide-database "${DB_DIR}/humann/chocophlan" \
  --protein-database "${DB_DIR}/humann/uniref" \
  --metaphlan-options "--bowtie2db ${DB_DIR}/metaphlan --index ${MPA_INDEX} --offline -t rel_ab_w_read_stats" \
  --remove-temp-output \
  --o-log "${OUT}/${SAMPLE}.humann.log"
rm -rf "$TMP"
log "done ${SAMPLE}"
