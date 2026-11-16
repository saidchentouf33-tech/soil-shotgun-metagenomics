#!/usr/bin/env bash
#SBATCH --job-name=02_sylph
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=logs/02_sylph_%j.log
# -----------------------------------------------------------------------------
# Step 2 — sylph genome-level profiling of ALL samples at once (ANI-based).
# Databases: GTDB r232 (bacteria/archaea), SMAG (40k soil MAGs, Ma et al. 2023),
# RefSeq fungi, TARA eukaryotic MAGs, IMG/VR 4.1 viruses.
# Input: QC'd, human-free reads from step 1 (analysis_ready_fastqs).
# Output: OUT_DIR/02_sylph/sylph_profile.tsv + per-sample taxonomic profiles.
# -----------------------------------------------------------------------------
source "${SLURM_SUBMIT_DIR}/workflow/common.sh"
IN="${OUT_DIR}/01_taxprofiler/analysis_ready_fastqs"
OUT="${OUT_DIR}/02_sylph"; mkdir -p "$OUT/taxprof"
SDB="${DB_DIR}/sylph"

# Collect paired files (one pair per sample after run merging)
# taxprofiler names them <sample>[_<run>]_1.<suffix>.fastq.gz ; mates differ only in _1/_2
mapfile -t R1S < <(find "$IN" -type f -regextype posix-extended -regex '.*_(R)?1(\.[^/]*)?\.f(ast)?q\.gz' | sort)
[[ ${#R1S[@]} -gt 0 ]] || { echo "no reads in $IN (did step 1 finish with save_analysis_ready_fastqs?)" >&2; exit 1; }
R2S=(); NAMES=()
for r1 in "${R1S[@]}"; do
  r2=$(sed -E 's#_(R?)1(\.[^/]*)?(\.f(ast)?q\.gz)$#_\12\2\3#' <<< "$r1")
  [[ -f "$r2" ]] || { echo "missing mate for $r1" >&2; exit 1; }
  R2S+=("$r2")
  NAMES+=("$(basename "$r1" | sed -E 's#_R?1(\.[^/]*)?\.f(ast)?q\.gz$##')")
done

log "sketching ${#R1S[@]} samples"
run_in "$C_SYLPH" sylph sketch -1 "${R1S[@]}" -2 "${R2S[@]}" -S "${NAMES[@]}" -t "$THREADS" -d "${OUT}/sketches"

log "profiling against 5 databases"
run_in "$C_SYLPH" sylph profile \
  "${SDB}/gtdb-r232-c200-dbv1.syldb" "${SDB}/SMAG-c200-v0.3.syldb" \
  "${SDB}/fungi-refseq-2025-10-11-c200-dbv1.syldb" "${SDB}/tara-eukmags-c200-v0.3.syldb" \
  "${SDB}/imgvr_c200_v0.3.0.syldb" \
  "${OUT}"/sketches/*.sylsp -t "$THREADS" -u -o "${OUT}/sylph_profile.tsv"

log "adding taxonomy"
export SYLPH_TAXONOMY_CONFIG="${SDB}/taxonomy/sylph-tax_config.json"   # written by db/download_databases.sh sylph
run_in "$C_SYLPHTAX" sylph-tax taxprof "${OUT}/sylph_profile.tsv"   -t GTDB_r232 SoilSMAG FungiRefSeq-latest TaraEukaryoticSMAG IMGVR_4.1   -o "${OUT}/taxprof/" --overwrite
run_in "$C_SYLPHTAX" sylph-tax merge "${OUT}"/taxprof/*.sylphmpa --column relative_abundance -o "${OUT}/sylph_merged_relabund.tsv"
log "done: ${OUT}"
