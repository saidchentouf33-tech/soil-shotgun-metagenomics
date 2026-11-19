#!/usr/bin/env bash
#SBATCH --job-name=08_np_reads
#SBATCH --cpus-per-task=32
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --output=logs/08_np_reads_%A_%a.log
# -----------------------------------------------------------------------------
# Step 8 — Nitrogen and phosphorus cycling genes in READS, split by domain
# (SLURM array, one task per SAMPLE; needs step 1).
#   DIAMOND blastx of QC'd, human-free reads vs NCycDB and PCycDB v1.1
#   (identity >= NP_READ_MIN_ID, alignment >= NP_READ_MIN_LEN_AA aa, e <= NP_READ_EVALUE;
#   hits to the databases' homolog decoys are discarded).
#   Each hit read pair is assigned to Bacteria / Archaea / Eukaryota / Viruses
#   from its Kaiju (nr_euk) classification -> bacterial N/P genes per million
#   bacterial read pairs.
# Output: OUT_DIR/08_np_reads/<sample>.np_reads.tsv
# -----------------------------------------------------------------------------
source "${SLURM_SUBMIT_DIR}/workflow/common.sh"
IN="${OUT_DIR}/01_taxprofiler/analysis_ready_fastqs"
KJ="${OUT_DIR}/01_taxprofiler/kaiju/${KAIJU_DB_NAME}"
OUT="${OUT_DIR}/08_np_reads"; mkdir -p "$OUT"
NP="${DB_DIR}/npcycle"
LIST="${SHEETS}/samples_merged.txt"
cut -f1 "${SHEETS}/samples.tsv" | tail -n +2 | sort -u > "$LIST"
SAMPLE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
[[ -n "$SAMPLE" ]] || { echo "no sample for task ${SLURM_ARRAY_TASK_ID}" >&2; exit 1; }

mapfile -t FILES < <(find "$IN" -type f -regextype posix-extended -regex ".*/${SAMPLE}[_.][^/]*\.f(ast)?q\.gz" | sort)
[[ ${#FILES[@]} -ge 1 ]] || { echo "no analysis-ready reads for $SAMPLE" >&2; exit 1; }
KFILE=$(find "$KJ" -maxdepth 1 -type f -regextype posix-extended -regex ".*/${SAMPLE}[_.][^/]*\.tsv" | head -1)
[[ -s "$KFILE" ]] || { echo "no Kaiju per-read file for $SAMPLE in $KJ" >&2; exit 1; }

TMP="${WORK_DIR}/np_tmp/${SAMPLE}"; mkdir -p "$TMP"
cat "${FILES[@]}" > "${TMP}/reads.fastq.gz"

for db in NCyc_100:ncyc PCycDBv1.1:pcyc; do
  name="${db%%:*}"; tag="${db##*:}"
  out="${OUT}/${SAMPLE}.${tag}.m8.gz"
  [[ -s "$out" ]] && continue
  log "DIAMOND ${SAMPLE} vs ${name}"
  run_in "$C_DIAMOND" diamond blastx --query "${TMP}/reads.fastq.gz" --db "${NP}/${name}.dmnd" \
    --out "${TMP}/${tag}.m8" --outfmt 6 qseqid sseqid pident length evalue bitscore \
    --id "${NP_READ_MIN_ID}" --evalue "${NP_READ_EVALUE}" --max-target-seqs 1 \
    --threads "$THREADS" --block-size 4 --index-chunks 1 --tmpdir "$TMP"
  gzip -c "${TMP}/${tag}.m8" > "$out"
done

python3 "${REPO}/bin/np_profile_reads.py" --sample "$SAMPLE" \
  --hits-n "${OUT}/${SAMPLE}.ncyc.m8.gz" --hits-p "${OUT}/${SAMPLE}.pcyc.m8.gz" \
  --map-n "${NP}/NCyc_id2gene.map" --map-p "${NP}/PCycDB_id2gene.map" \
  --proc-n "${REPO}/config/ncyc_gene_process.tsv" --proc-p "${REPO}/config/pcyc_gene_process.tsv" \
  --kaiju "$KFILE" --nodes "${DB_DIR}/taxdump/nodes.dmp" --merged "${DB_DIR}/taxdump/merged.dmp" \
  --min-id "${NP_READ_MIN_ID}" --min-len "${NP_READ_MIN_LEN_AA}" \
  --out "${OUT}/${SAMPLE}.np_reads.tsv"
rm -rf "$TMP"
