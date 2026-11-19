#!/usr/bin/env bash
#SBATCH --job-name=01_taxprofiler
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/01_taxprofiler_%j.log
#SBATCH --signal=B:USR1@900
#SBATCH --requeue
#SBATCH --open-mode=append
# -----------------------------------------------------------------------------
# Step 1 — nf-core/taxprofiler: read QC + human removal + multi-database taxonomy.
#   fastp (adapters, quality, length >= 50, low-complexity filter)
#   run merging (original run + rerun of the same library)
#   Bowtie2 vs human T2T-CHM13v2.0 -> human reads removed before profiling
#   Nonpareil metagenome coverage (is sequencing depth sufficient for soil?)
#   Kraken2 + Bracken on NCBI core_nt  (all domains: bacteria, archaea, fungi,
#       plants incl. wheat, protists, animals, viruses)
#   Kaiju on NCBI nr_euk               (protein level; best for novel soil taxa)
#   MetaPhlAn 4                        (marker genes; bacteria/archaea/eukaryotes)
#   taxpasta standardised tables, Krona plots, MultiQC report
# This is a Nextflow head job: it submits all tasks to SLURM itself.
# -----------------------------------------------------------------------------
source "${SLURM_SUBMIT_DIR}/workflow/common.sh"
NF=$(nextflow_bin)
DBSHEET="${DB_DIR}/taxprofiler_databases.csv"
[[ -s "$DBSHEET" ]] || { echo "Missing $DBSHEET — run: bash db/download_databases.sh sheet" >&2; exit 1; }
cp "$DBSHEET" "${PARAMS_USED}/taxprofiler_databases.csv"

cat > "${PARAMS_USED}/taxprofiler.params.yaml" <<EOF
input: "${TP_SHEET:-${SHEETS}/taxprofiler_samplesheet.csv}"
databases: "${DBSHEET}"
outdir: "${OUT_DIR}/01_taxprofiler"
multiqc_title: "${PROJECT_NAME} taxonomic profiling"

# --- read QC --------------------------------------------------------------
perform_shortread_qc: true
shortread_qc_tool: fastp
shortread_qc_minlength: 50
shortread_qc_mergepairs: false        # keep pairs: better for Kraken2/Kaiju
shortread_qc_dedup: false             # duplicates are kept (abundance signal); rate reported by fastp
perform_shortread_complexityfilter: true
shortread_complexityfilter_tool: bbduk
shortread_complexityfilter_entropy: 0.3
perform_shortread_redundancyestimation: true   # Nonpareil coverage
shortread_redundancyestimation_mode: kmer
perform_runmerging: true              # merge runs of the same library after QC
save_preprocessed_reads: false
save_analysis_ready_fastqs: true      # QC'd, human-free reads -> reused by sylph and HUMAnN steps

# --- human removal ---------------------------------------------------------
perform_shortread_hostremoval: true
hostremoval_reference: "${DB_DIR}/hosts/human/chm13v2.0.fna.gz"
shortread_hostremoval_index: "${DB_DIR}/hosts/human/bowtie2"
save_hostremoval_index: false

# --- profilers -------------------------------------------------------------
run_kraken2: true
run_bracken: true
bracken_save_intermediatekraken2: true   # full Kraken2 report with every rank (kingdoms, wheat, human)
kraken2_save_readclassifications: false
run_kaiju: true
kaiju_taxon_rank: species
kaiju_expand_viruses: true
run_metaphlan: true

# --- outputs -----------------------------------------------------------------
run_profile_standardisation: true
standardisation_taxpasta_format: tsv
taxpasta_taxonomy_dir: "${DB_DIR}/taxdump"
taxpasta_add_name: true
taxpasta_add_rank: true
taxpasta_add_lineage: true
taxpasta_add_ranklineage: true
run_krona: true
EOF

cd "$(nf_launch_dir taxprofiler)"
run_with_requeue "$NF" run nf-core/taxprofiler -r "${TAXPROFILER_VERSION}" \
  -profile "${NF_PROFILE}" \
  -c "${NF_CONFIG}" \
  -params-file "${PARAMS_USED}/taxprofiler.params.yaml" \
  -work-dir "${WORK_DIR}/taxprofiler" \
  -with-report "${OUT_DIR}/01_taxprofiler/pipeline_info/nf_report.html" \
  -resume
