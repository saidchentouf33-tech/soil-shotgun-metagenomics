#!/usr/bin/env bash
#SBATCH --job-name=03_hostplant
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --output=logs/03_hostplant_%A_%a.log
# -----------------------------------------------------------------------------
# Step 3 — direct quantification of HUMAN and WHEAT DNA in each raw run (array).
# Competitive mapping (minimap2 -x sr) against one combined index of
# human T2T-CHM13v2.0 + wheat IWGSC RefSeq v2.1, so each read goes to the better
# genome. Counts primary alignments with MAPQ >= 20 (confident) per genome;
# MAPQ < 20 hits are reported separately (conserved / repetitive / ambiguous).
# Complements Kraken2 core_nt (taxid 9606 human, 4565 Triticum aestivum) with an
# alignment-based estimate that is easy to defend in a paper.
# Output: OUT_DIR/03_host_plant/<sample>__<run>.tsv
# -----------------------------------------------------------------------------
source "${SLURM_SUBMIT_DIR}/workflow/common.sh"
array_row "${SLURM_ARRAY_TASK_ID}"
OUT="${OUT_DIR}/03_host_plant"; mkdir -p "$OUT"
TAG="${SAMPLE}__${RUN}"
IDX="${DB_DIR}/hosts/human_wheat.sr.mmi"
[[ -s "$IDX" ]] || { echo "missing $IDX — run: sbatch db/submit_download.sbatch hostindex" >&2; exit 1; }

log "mapping ${TAG}"
# --split-prefix merges hits correctly when the index has several parts (built on computers with less RAM)
SPLIT="${WORK_DIR}/mm2split/${TAG}"; mkdir -p "${WORK_DIR}/mm2split"
run_in "$C_MINIMAP2" minimap2 -ax sr -t "$THREADS" --secondary=no --split-prefix "$SPLIT" "$IDX" "$R1" "$R2" 2> "${OUT}/${TAG}.minimap2.log" \
 | run_in "$C_SAMTOOLS" samtools view -F 0x900 - \
 | awk -v s="$SAMPLE" -v r="$RUN" 'BEGIN{OFS="\t"}
     { n++
       if (int($2/4)%2==1) { un++; next }
       g = ($3 ~ /^HUMAN__/) ? "human" : (($3 ~ /^WHEAT__/) ? "wheat" : "other")
       if ($5 >= 20) hq[g]++; else lq[g]++ }
     END{
       print "sample","run","reads_total","unmapped","human_mapq20","wheat_mapq20","human_lowmapq","wheat_lowmapq","pct_human","pct_wheat"
       print s, r, n, un+0, hq["human"]+0, hq["wheat"]+0, lq["human"]+0, lq["wheat"]+0,
             (n ? sprintf("%.4f", 100*hq["human"]/n) : "NA"), (n ? sprintf("%.4f", 100*hq["wheat"]/n) : "NA") }' \
 > "${OUT}/${TAG}.tsv"
cat "${OUT}/${TAG}.tsv"
