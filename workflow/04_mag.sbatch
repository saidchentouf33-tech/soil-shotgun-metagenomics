#!/usr/bin/env bash
#SBATCH --job-name=04_mag
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=14-00:00:00
#SBATCH --output=logs/04_mag_%j.log
#SBATCH --signal=B:USR1@900
#SBATCH --requeue
#SBATCH --open-mode=append
# -----------------------------------------------------------------------------
# Step 4 — nf-core/mag: assembly, genome binning, MAG quality and taxonomy,
# virus and eukaryote detection. This recovers organisms that NO database
# contains (the main reason soil reads stay unclassified).
#   fastp + human removal (Bowtie2, T2T-CHM13v2.0)
#   MEGAHIT per-sample assembly (metaSPAdes skipped: RAM-prohibitive for soil)
#   Binning: MetaBAT2, MaxBin2, CONCOCT, SemiBin2 (soil model); reads of all
#     samples in the same treatment group are mapped to each assembly
#     (binning_map_mode=group) for differential coverage
#   DAS Tool bin refinement, CheckM2 completeness/contamination
#   Tiara domain classification (prokaryote vs eukaryote bins, e.g. fungi)
#   GTDB-Tk r232 taxonomy of prokaryotic MAGs
#   geNomad viruses and plasmids on all contigs
# -----------------------------------------------------------------------------
source "${SLURM_SUBMIT_DIR}/workflow/common.sh"
NF=$(nextflow_bin)

cat > "${PARAMS_USED}/mag.params.yaml" <<EOF
input: "${MAG_SHEET:-${SHEETS}/mag_samplesheet.csv}"
outdir: "${OUT_DIR}/04_mag"
multiqc_title: "${PROJECT_NAME} MAGs"

# --- reads -------------------------------------------------------------------
clip_tool: fastp
reads_minlength: 50
host_fasta: "${DB_DIR}/hosts/human/chm13v2.0.fna.gz"
host_fasta_bowtie2index: "${DB_DIR}/hosts/human/bowtie2"
keep_phix: false

# --- assembly ------------------------------------------------------------------
skip_spades: true
skip_spadeshybrid: true
skip_megahit: false
megahit_options: "--presets meta-large"     # recommended for complex soil metagenomes
coassemble_group: false

# --- binning -------------------------------------------------------------------
binning_map_mode: ${MAG_BINNING_MODE:-group}
min_contig_size: 1500
skip_metabat2: false
skip_maxbin2: false
skip_concoct: false
skip_semibin: false
semibin_environment: soil
refine_bins_dastool: true
postbinning_input: both
bin_domain_classification: true
bin_domain_classification_tool: tiara

# --- bin QC and taxonomy -------------------------------------------------------
run_checkm2: true
checkm2_db: "$(ls -d ${DB_DIR}/checkm2/*/uniref100.KO.1.dmnd 2>/dev/null | head -1)"
skip_gtdbtk: ${MAG_SKIP_GTDBTK:-false}
gtdb_db: "$(ls -d ${DB_DIR}/gtdbtk/release* 2>/dev/null | head -1)"
gtdbtk_min_completeness: 50
gtdbtk_max_contamination: 10
skip_prokka: true        # functional annotation is done in step 5 (funcscan) and HUMAnN

# --- viruses -------------------------------------------------------------------
run_virus_identification: true
genomad_db: "$(ls -d ${DB_DIR}/genomad/genomad_db 2>/dev/null | head -1)"
EOF

grep -E '^(checkm2_db|genomad_db): ""' "${PARAMS_USED}/mag.params.yaml" && \
  { echo "A MAG database is missing — run: bash db/download_databases.sh mag" >&2; exit 1; }
if [[ "${MAG_SKIP_GTDBTK:-false}" != "true" ]] && grep -qE '^gtdb_db: ""' "${PARAMS_USED}/mag.params.yaml"; then
  echo "GTDB-Tk database missing — run: bash db/download_databases.sh mag (or set MAG_SKIP_GTDBTK=true)" >&2; exit 1
fi

cd "$(nf_launch_dir mag)"
run_with_requeue "$NF" run nf-core/mag -r "${MAG_VERSION}" \
  -profile "${NF_PROFILE}" \
  -c "${NF_CONFIG}" \
  -params-file "${PARAMS_USED}/mag.params.yaml" \
  -work-dir "${WORK_DIR}/mag" \
  -resume
