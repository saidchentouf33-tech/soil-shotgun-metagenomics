#!/usr/bin/env bash
#SBATCH --job-name=05_funcscan
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=14-00:00:00
#SBATCH --output=logs/05_funcscan_%j.log
#SBATCH --signal=B:USR1@900
#SBATCH --requeue
#SBATCH --open-mode=append
# -----------------------------------------------------------------------------
# Step 5 — nf-core/funcscan on the assemblies from step 4 (gene-level function).
#   Pyrodigal gene calling on contigs >= MIN_CONTIG bp
#   InterProScan (Pfam, PANTHER, PROSITE) protein domains        [RUN_INTERPROSCAN]
#   dbCAN CAZymes (carbohydrate degradation: residue/straw turnover)
#   Antibiotic resistance genes: AMRFinderPlus, RGI/CARD, DeepARG, fARGene, ABRicate
#   Biosynthetic gene clusters: antiSMASH, GECCO
#   Antimicrobial peptides: ampir, Macrel, AMPlify
# Databases are downloaded by the pipeline on first use (needs internet on the
# Nextflow head node's tasks) and kept in OUT_DIR/05_funcscan/databases (--save_db).
# -----------------------------------------------------------------------------
source "${SLURM_SUBMIT_DIR}/workflow/common.sh"
NF=$(nextflow_bin)
MIN_CONTIG="${MIN_CONTIG:-1000}"
RUN_INTERPROSCAN="${RUN_INTERPROSCAN:-true}"

ASM="${OUT_DIR}/04_mag/Assembly/MEGAHIT"
FILT="${OUT_DIR}/05_funcscan_input"; mkdir -p "$FILT"
SHEET="${SHEETS}/funcscan_samplesheet.csv"
echo "sample,fasta" > "$SHEET"
shopt -s nullglob
for fa in "$ASM"/*.contigs.fa.gz; do
  s=$(basename "$fa" .contigs.fa.gz); s="${s#MEGAHIT-}"
  out="${FILT}/${s}.min${MIN_CONTIG}.fa.gz"
  [[ -s "$out" ]] || run_in "$C_SEQKIT" seqkit seq -m "$MIN_CONTIG" -j "$THREADS" "$fa" -o "$out"
  echo "${s},${out}" >> "$SHEET"
done
[[ $(wc -l < "$SHEET") -gt 1 ]] || { echo "no assemblies in $ASM (run step 4 first)" >&2; exit 1; }

cat > "${PARAMS_USED}/funcscan.params.yaml" <<EOF
input: "${SHEET}"
outdir: "${OUT_DIR}/05_funcscan"
multiqc_title: "${PROJECT_NAME} functional screening"
annotation_tool: pyrodigal
save_annotations: true
save_db: true
run_protein_annotation: ${RUN_INTERPROSCAN}
protein_annotation_interproscan_applications: "Pfam,PANTHER,ProSiteProfiles,ProSitePatterns"
run_cazyme_screening: true
run_arg_screening: true
run_bgc_screening: true
run_amp_screening: true
bgc_mincontiglength: 3000
EOF

cd "$(nf_launch_dir funcscan)"
run_with_requeue "$NF" run nf-core/funcscan -r "${FUNCSCAN_VERSION}" \
  -profile "${NF_PROFILE}" \
  -c "${NF_CONFIG}" \
  -params-file "${PARAMS_USED}/funcscan.params.yaml" \
  -work-dir "${WORK_DIR}/funcscan" \
  -resume
