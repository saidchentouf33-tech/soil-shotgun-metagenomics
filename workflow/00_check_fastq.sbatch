#!/usr/bin/env bash
#SBATCH --job-name=00_check
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --output=logs/00_check_%A_%a.log
# -----------------------------------------------------------------------------
# Step 0 — integrity and basic statistics of every raw FASTQ pair (SLURM array).
#   * gzip integrity (truncated downloads are the most common silent failure)
#   * md5 checksums (compare with the provider's list; keep for ENA/SRA submission)
#   * seqkit stats: reads, bases, length, Q20/Q30, GC, N50
#   * R1/R2 read count and read-name agreement (pair sync)
# Output: OUT_DIR/00_fastq_check/<sample>__<run>.tsv ; summarise with bin/summarise_fastq_checks.py
# -----------------------------------------------------------------------------
source "${SLURM_SUBMIT_DIR}/workflow/common.sh"
array_row "${SLURM_ARRAY_TASK_ID}"
OUT="${OUT_DIR}/00_fastq_check"; mkdir -p "$OUT"
TAG="${SAMPLE}__${RUN}"
log "checking ${TAG}"

status="PASS"; notes=()
for f in "$R1" "$R2"; do
  if ! gzip -t "$f" 2>/dev/null; then status="FAIL"; notes+=("corrupt_gzip:$(basename "$f")"); fi
done
md5_1=$(md5sum "$R1" | cut -d' ' -f1)
md5_2=$(md5sum "$R2" | cut -d' ' -f1)

run_in "$C_SEQKIT" seqkit stats -a -T -j "$THREADS" "$R1" "$R2" > "${OUT}/${TAG}.seqkit.tsv"
n1=$(awk -F'\t' 'NR==2{print $4}' "${OUT}/${TAG}.seqkit.tsv")
n2=$(awk -F'\t' 'NR==3{print $4}' "${OUT}/${TAG}.seqkit.tsv")
[[ "$n1" == "$n2" ]] || { status="FAIL"; notes+=("read_count_mismatch:${n1}_vs_${n2}"); }

# read names of the first 100k pairs must match (ignoring /1 /2 and comment)
mism=$(paste <(zcat "$R1" | awk 'NR%4==1' | head -100000 | cut -d' ' -f1 | sed 's#/1$##') \
             <(zcat "$R2" | awk 'NR%4==1' | head -100000 | cut -d' ' -f1 | sed 's#/2$##') | awk '$1!=$2' | wc -l)
[[ "$mism" -eq 0 ]] || { status="FAIL"; notes+=("pair_name_mismatch_first100k:${mism}"); }

printf "sample\trun\tfastq_1\tfastq_2\tmd5_1\tmd5_2\treads_pairs\tstatus\tnotes\n" > "${OUT}/${TAG}.tsv"
printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$SAMPLE" "$RUN" "$(basename "$R1")" "$(basename "$R2")" \
  "$md5_1" "$md5_2" "$n1" "$status" "$(IFS=';'; echo "${notes[*]:-}")" >> "${OUT}/${TAG}.tsv"
log "${TAG}: ${status} ${notes[*]:-}"
[[ "$status" == "PASS" ]]
