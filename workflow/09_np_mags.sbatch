#!/usr/bin/env bash
#SBATCH --job-name=09_np_mags
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=72:00:00
#SBATCH --output=logs/09_np_mags_%A_%a.log
# -----------------------------------------------------------------------------
# Step 9 — Nitrogen and phosphorus pathways in BACTERIAL GENOMES (MAGs).
#
#   sbatch workflow/09_np_mags.sbatch prepare                 (once, after step 4)
#   sbatch --array=1-<n_samples> workflow/09_np_mags.sbatch abundance   (after prepare + step 1)
#
# prepare:  MAGs with CheckM2 completeness >= MAG_MIN_COMPLETENESS and contamination
#           <= MAG_MAX_CONTAMINATION, classified as Bacteria/Archaea by GTDB-Tk
#           -> dRep species-level catalogue (ANI DREP_ANI) -> Pyrodigal genes
#           -> DIAMOND blastp vs NCycDB / PCycDB + KOfamScan (KEGG KOs)
#           -> genome x N/P gene table (copies per genome)
# abundance: CoverM relative abundance of every catalogue genome in each sample
#           (all samples against ONE catalogue, so treatments are comparable).
# Community-level bacterial N/P potential = sum(genome abundance x gene copies),
# computed in step 7.
# -----------------------------------------------------------------------------
source "${SLURM_SUBMIT_DIR}/workflow/common.sh"
MODE="${1:-prepare}"
OUT="${OUT_DIR}/09_np_mags"; mkdir -p "$OUT"
NP="${DB_DIR}/npcycle"

if [[ "$MODE" == "prepare" ]]; then
  python3 "${REPO}/bin/np_mags.py" select --mag-dir "${OUT_DIR}/04_mag" --out "$OUT" \
    --min-comp "$MAG_MIN_COMPLETENESS" --max-cont "$MAG_MAX_CONTAMINATION"

  log "dRep dereplication at ANI ${DREP_ANI}"
  run_in "$C_DREP" dRep dereplicate "${OUT}/drep" -g "${OUT}/genome_list.txt" \
    --genomeInfo "${OUT}/genomeInfo.csv" -sa "$DREP_ANI" -comp "$MAG_MIN_COMPLETENESS" \
    -con "$MAG_MAX_CONTAMINATION" -p "$THREADS"
  python3 "${REPO}/bin/np_mags.py" rename --in-dir "${OUT}/drep/dereplicated_genomes" --out-dir "${OUT}/catalogue"

  log "gene prediction"
  mkdir -p "${OUT}/proteins"
  for fa in "${OUT}"/catalogue/*.fa; do
    g=$(basename "$fa" .fa)
    [[ -s "${OUT}/proteins/${g}.faa" ]] || run_in "$C_PYRODIGAL" pyrodigal -i "$fa" -a "${OUT}/proteins/${g}.faa" -p single -o /dev/null
  done
  cat "${OUT}"/proteins/*.faa | sed 's/\*$//' > "${OUT}/catalogue_proteins.faa"

  for db in NCyc_100:ncyc PCycDBv1.1:pcyc; do
    name="${db%%:*}"; tag="${db##*:}"
    run_in "$C_DIAMOND" diamond blastp --query "${OUT}/catalogue_proteins.faa" --db "${NP}/${name}.dmnd" \
      --out "${OUT}/catalogue.${tag}.m8" --outfmt 6 qseqid sseqid pident length qcovhsp evalue bitscore \
      --id "$NP_MAG_MIN_ID" --query-cover "$NP_MAG_MIN_QCOV" --evalue 1e-10 --max-target-seqs 1 \
      --more-sensitive --threads "$THREADS"
  done

  log "KOfamScan"
  run_in "$C_KOFAM" exec_annotation -p "${DB_DIR}/kofam/profiles" -k "${DB_DIR}/kofam/ko_list" \
    --cpu "$THREADS" --tmp-dir "${WORK_DIR}/kofam_tmp" -f detail-tsv \
    -o "${OUT}/catalogue.kofam.tsv" "${OUT}/catalogue_proteins.faa"

  python3 "${REPO}/bin/np_mags.py" genes --ncyc "${OUT}/catalogue.ncyc.m8" --pcyc "${OUT}/catalogue.pcyc.m8" \
    --kofam "${OUT}/catalogue.kofam.tsv" --map-n "${NP}/NCyc_id2gene.map" --map-p "${NP}/PCycDB_id2gene.map" \
    --proc-n "${REPO}/config/ncyc_gene_process.tsv" --proc-p "${REPO}/config/pcyc_gene_process.tsv" \
    --gene-sets "${REPO}/config/np_gene_sets.tsv" --min-id "$NP_MAG_MIN_ID" --min-qcov "$NP_MAG_MIN_QCOV" \
    --out "${OUT}/mag_np_genes.tsv"
  log "prepare done: $(ls "${OUT}"/catalogue/*.fa | wc -l) genomes in catalogue"

elif [[ "$MODE" == "abundance" ]]; then
  LIST="${SHEETS}/samples_merged.txt"
  cut -f1 "${SHEETS}/samples.tsv" | tail -n +2 | sort -u > "$LIST"
  SAMPLE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
  IN="${OUT_DIR}/01_taxprofiler/analysis_ready_fastqs"
  mapfile -t R1S < <(find "$IN" -type f -regextype posix-extended -regex ".*/${SAMPLE}[_.][^/]*_R?1(\.[^/]*)?\.f(ast)?q\.gz" | sort)
  [[ ${#R1S[@]} -ge 1 ]] || { echo "no reads for $SAMPLE" >&2; exit 1; }
  R2S=(); for r in "${R1S[@]}"; do R2S+=("$(sed -E 's#_(R?)1(\.[^/]*)?(\.f(ast)?q\.gz)$#_\12\2\3#' <<< "$r")"); done
  TMP="${WORK_DIR}/coverm_tmp/${SAMPLE}"; mkdir -p "$TMP" "${OUT}/coverm"
  cat "${R1S[@]}" > "${TMP}/R1.fq.gz"; cat "${R2S[@]}" > "${TMP}/R2.fq.gz"
  run_in "$C_COVERM" coverm genome -1 "${TMP}/R1.fq.gz" -2 "${TMP}/R2.fq.gz" \
    --genome-fasta-directory "${OUT}/catalogue" -x fa --mapper minimap2-sr \
    --methods relative_abundance mean covered_fraction \
    --min-read-percent-identity 95 --min-read-aligned-percent 75 \
    -t "$THREADS" -o "${OUT}/coverm/${SAMPLE}.tsv"
  sed -i "1s#\t[^\t]*R1.fq.gz#\t${SAMPLE}#g" "${OUT}/coverm/${SAMPLE}.tsv"
  rm -rf "$TMP"
else
  echo "usage: sbatch workflow/09_np_mags.sbatch prepare | --array=1-N ... abundance" >&2; exit 1
fi
