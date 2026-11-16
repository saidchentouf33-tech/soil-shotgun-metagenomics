#!/usr/bin/env bash
# =============================================================================
# Download and prepare every reference database used by the workflow.
#
#   bash db/download_databases.sh all            # everything (≈ 0.9 TB download)
#   bash db/download_databases.sh kraken2 kaiju  # selected modules only
#   bash db/download_databases.sh list           # show modules and sizes
#
# Run it on a node WITH internet (see db/submit_download.sbatch). It is
# resumable: finished modules leave a .done flag and are skipped on re-run;
# partial downloads continue where they stopped (wget -c).
# Every download is logged with URL, date and checksum in DB_DIR/MANIFEST.tsv,
# which documents database versions for the Methods section.
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${HERE}/../config/project.env"
for m in ${MODULES_TO_LOAD:-}; do module load "$m" 2>/dev/null || true; done

mkdir -p "${DB_DIR}"
MANIFEST="${DB_DIR}/MANIFEST.tsv"
[[ -s "$MANIFEST" ]] || printf "module\tfile\turl\tdownloaded_utc\tbytes\tmd5\n" > "$MANIFEST"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

log()  { printf '[%s] %s\n' "$(date -u +%FT%TZ)" "$*"; }
done_flag() { [[ -f "${DB_DIR}/.$1.done" ]]; }
mark_done() { touch "${DB_DIR}/.$1.done"; log "module $1 finished"; }
run_in() { local img="$1"; shift; apptainer exec -B "${DB_DIR}" "$img" "$@"; }

# fetch <module> <url> <dest-file>
fetch() {
  local mod="$1" url="$2" dest="$3"
  mkdir -p "$(dirname "$dest")"
  log "downloading $url"
  wget -c -q --show-progress --tries=20 --waitretry=30 -O "$dest" "$url"
  local bytes md5
  bytes=$(stat -c %s "$dest")
  md5=$(md5sum "$dest" | cut -d' ' -f1)
  printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$mod" "${dest#${DB_DIR}/}" "$url" "$(date -u +%FT%TZ)" "$bytes" "$md5" >> "$MANIFEST"
}

# ---------------------------------------------------------------------------
# 1. NCBI taxonomy dump (taxpasta names/lineages, Krona)          ~80 MB
# ---------------------------------------------------------------------------
db_taxdump() {
  done_flag taxdump && return
  fetch taxdump https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz "${DB_DIR}/taxdump/taxdump.tar.gz"
  tar -xzf "${DB_DIR}/taxdump/taxdump.tar.gz" -C "${DB_DIR}/taxdump" names.dmp nodes.dmp merged.dmp delnodes.dmp
  mark_done taxdump
}

# ---------------------------------------------------------------------------
# 2. Kraken2 core_nt (all of NCBI core nt: bacteria, archaea, fungi, plants
#    incl. wheat, protists, animals incl. human, viruses)   264 GB download,
#    ~270 GB RAM to run (or --memory-mapping). Bracken k-mer files included.
# ---------------------------------------------------------------------------
KRAKEN2_CORE_NT_URL="https://genome-idx.s3.amazonaws.com/kraken/k2_core_nt_20251015.tar.gz"
db_kraken2() {
  done_flag kraken2 && return
  local d="${DB_DIR}/kraken2/core_nt_20251015"
  fetch kraken2 "$KRAKEN2_CORE_NT_URL" "${DB_DIR}/kraken2/k2_core_nt_20251015.tar.gz"
  mkdir -p "$d"; tar -xzf "${DB_DIR}/kraken2/k2_core_nt_20251015.tar.gz" -C "$d"
  ls "$d"/hash.k2d "$d"/database150mers.kmer_distrib >/dev/null
  rm -f "${DB_DIR}/kraken2/k2_core_nt_20251015.tar.gz"   # free 264 GB
  mark_done kraken2
}

# Optional, smaller alternative/complement: Kraken2 PlusPFP (RefSeq bacteria,
# archaea, viruses, plasmid, human, UniVec, protozoa, fungi, plant)  214 GB
db_kraken2_pluspfp() {
  done_flag kraken2_pluspfp && return
  local d="${DB_DIR}/kraken2/pluspfp_20261022"
  fetch kraken2_pluspfp https://genome-idx.s3.amazonaws.com/kraken/k2_pluspfp_20261022.tar.gz "${DB_DIR}/kraken2/k2_pluspfp_20261022.tar.gz"
  mkdir -p "$d"; tar -xzf "${DB_DIR}/kraken2/k2_pluspfp_20261022.tar.gz" -C "$d"
  rm -f "${DB_DIR}/kraken2/k2_pluspfp_20261022.tar.gz"
  mark_done kraken2_pluspfp
}

# ---------------------------------------------------------------------------
# 3. Kaiju (protein level — much more sensitive for novel soil taxa)
#    nr_euk: NCBI nr bacteria, archaea, viruses, fungi & microbial eukaryotes
#    87.5 GB download, ~ 200 GB RAM.  + fungi and viruses subsets (small).
# ---------------------------------------------------------------------------
db_kaiju() {
  done_flag kaiju && return
  local base="https://kaiju-idx.s3.eu-central-1.amazonaws.com"
  for f in 2023/kaiju_db_nr_euk_2023-05-10.tgz 2026/kaiju_db_fungi_2026-09-18.tgz 2026/kaiju_db_viruses_2026-09-18.tgz; do
    local name; name=$(basename "$f" .tgz)
    fetch kaiju "${base}/${f}" "${DB_DIR}/kaiju/${name}.tgz"
    mkdir -p "${DB_DIR}/kaiju/${name}"
    tar -xzf "${DB_DIR}/kaiju/${name}.tgz" -C "${DB_DIR}/kaiju/${name}"
    rm -f "${DB_DIR}/kaiju/${name}.tgz"
  done
  mark_done kaiju
}

# ---------------------------------------------------------------------------
# 4. MetaPhlAn 4.1.1 marker DB (vJun23_202403) — shared with HUMAnN 3.9   ~ 20 GB
#    (MetaPhlAn includes bacteria, archaea, and eukaryotic SGBs incl. fungi)
# ---------------------------------------------------------------------------
MPA_INDEX="mpa_vJun23_CHOCOPhlAnSGB_202403"
db_metaphlan() {
  done_flag metaphlan && return
  mkdir -p "${DB_DIR}/metaphlan"
  run_in "$C_METAPHLAN" metaphlan --install --index "$MPA_INDEX" --bowtie2db "${DB_DIR}/metaphlan" --nproc "$THREADS"
  echo "$MPA_INDEX" > "${DB_DIR}/metaphlan/mpa_latest"
  printf "metaphlan\t%s\tmetaphlan --install --index %s\t%s\tNA\tNA\n" "metaphlan/" "$MPA_INDEX" "$(date -u +%FT%TZ)" >> "$MANIFEST"
  mark_done metaphlan
}

# ---------------------------------------------------------------------------
# 5. sylph genome databases (ANI-based, very fast, low RAM)
#    GTDB r232 (bacteria/archaea), SMAG soil MAG catalogue (Ma et al. 2023),
#    RefSeq fungi, TARA eukaryotic MAGs, IMG/VR 4.1 viruses, + taxonomy files
# ---------------------------------------------------------------------------
db_sylph() {
  done_flag sylph && return
  local base="https://storage.googleapis.com/sylph-stuff"
  for f in gtdb-r232-c200-dbv1.syldb SMAG-c200-v0.3.syldb fungi-refseq-2025-10-11-c200-dbv1.syldb \
           tara-eukmags-c200-v0.3.syldb imgvr_c200_v0.3.0.syldb; do
    fetch sylph "${base}/${f}" "${DB_DIR}/sylph/${f}"
  done
  mkdir -p "${DB_DIR}/sylph/taxonomy"
  # config file location is shared with workflow/02_sylph.sbatch
  export SYLPH_TAXONOMY_CONFIG="${DB_DIR}/sylph/taxonomy/sylph-tax_config.json"
  run_in "$C_SYLPHTAX" sylph-tax download --download-to "${DB_DIR}/sylph/taxonomy/"
  mark_done sylph
}

# ---------------------------------------------------------------------------
# 6. Host / plant references
#    Human T2T-CHM13v2.0: FASTA + prebuilt Bowtie2 index (host REMOVAL)
#    Wheat IWGSC RefSeq v2.1 (Ensembl Plants release 63): FASTA
#    Combined human+wheat minimap2 index (host/plant QUANTIFICATION)
# ---------------------------------------------------------------------------
db_hosts() {
  done_flag hosts && return
  local d="${DB_DIR}/hosts"
  fetch hosts https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/009/914/755/GCA_009914755.4_T2T-CHM13v2.0/GCA_009914755.4_T2T-CHM13v2.0_genomic.fna.gz "${d}/human/chm13v2.0.fna.gz"
  fetch hosts https://genome-idx.s3.amazonaws.com/bt/chm13v2.0.zip "${d}/human/chm13v2.0.zip"
  mkdir -p "${d}/human/bowtie2"; unzip -o -q "${d}/human/chm13v2.0.zip" -d "${d}/human/bowtie2"
  # flatten (zip contains a folder) so the directory holds the *.bt2 files directly
  find "${d}/human/bowtie2" -mindepth 2 -name '*.bt2' -exec mv {} "${d}/human/bowtie2/" \;
  rm -f "${d}/human/chm13v2.0.zip"
  fetch hosts https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63/fasta/triticum_aestivum/dna/Triticum_aestivum.IWGSC.dna.toplevel.fa.gz "${d}/wheat/IWGSC_v2.1.toplevel.fa.gz"
  mark_done hosts
}

# Combined reference with genome prefixes in sequence names, and minimap2 index.
# Needs ~ 80 GB RAM and a few hours: run as its own job (db/submit_download.sbatch hostindex).
db_hostindex() {
  done_flag hostindex && return
  done_flag hosts || db_hosts
  local d="${DB_DIR}/hosts"
  log "building combined human+wheat reference"
  { zcat "${d}/human/chm13v2.0.fna.gz" | sed 's/^>/>HUMAN__/' ;
    zcat "${d}/wheat/IWGSC_v2.1.toplevel.fa.gz" | sed 's/^>/>WHEAT__/' ; } > "${d}/human_wheat.fa"
  run_in "$C_MINIMAP2" minimap2 -x sr -I 40G -t "$THREADS" -d "${d}/human_wheat.sr.mmi" "${d}/human_wheat.fa"
  rm -f "${d}/human_wheat.fa"
  mark_done hostindex
}

# ---------------------------------------------------------------------------
# 7. MAG databases: GTDB-Tk r232 (60.8 GB), CheckM2 (~3 GB), geNomad (~1.5 GB)
# ---------------------------------------------------------------------------
db_mag() {
  done_flag mag && return
  fetch mag https://data.gtdb.aau.ecogenomic.org/releases/release232/232.0/auxillary_files/gtdbtk_package/full_package/gtdbtk_r232_data.tar.gz "${DB_DIR}/gtdbtk/gtdbtk_r232_data.tar.gz"
  tar -xzf "${DB_DIR}/gtdbtk/gtdbtk_r232_data.tar.gz" -C "${DB_DIR}/gtdbtk"
  rm -f "${DB_DIR}/gtdbtk/gtdbtk_r232_data.tar.gz"
  mkdir -p "${DB_DIR}/checkm2" "${DB_DIR}/genomad"
  run_in docker://quay.io/biocontainers/checkm2:1.1.0--pyhdfd78af_2 checkm2 database --download --path "${DB_DIR}/checkm2"
  run_in docker://quay.io/biocontainers/genomad:1.11.2--pyhdfd78af_0 genomad download-database "${DB_DIR}/genomad"
  printf "mag\tcheckm2/ genomad/\ttool downloaders (checkm2 1.1.0, genomad 1.11.2)\t%s\tNA\tNA\n" "$(date -u +%FT%TZ)" >> "$MANIFEST"
  mark_done mag
}

# ---------------------------------------------------------------------------
# 8. HUMAnN 3.9 (read-based function: UniRef90 gene families, MetaCyc pathways)
#    ChocoPhlAn (~16 GB) + UniRef90 DIAMOND (~20 GB) + utility mapping (~2.5 GB)
# ---------------------------------------------------------------------------
db_humann() {
  done_flag humann && return
  mkdir -p "${DB_DIR}/humann"
  run_in "$C_HUMANN" humann_databases --download chocophlan full "${DB_DIR}/humann" --update-config no
  run_in "$C_HUMANN" humann_databases --download uniref uniref90_diamond "${DB_DIR}/humann" --update-config no
  run_in "$C_HUMANN" humann_databases --download utility_mapping full "${DB_DIR}/humann" --update-config no
  printf "humann\thumann/\thumann_databases 3.9 (chocophlan full, uniref90_diamond, utility_mapping full)\t%s\tNA\tNA\n" "$(date -u +%FT%TZ)" >> "$MANIFEST"
  mark_done humann
}

# ---------------------------------------------------------------------------
# 9. Nitrogen and phosphorus cycling gene databases               ~1.2 GB + 1.6 GB
#    NCycDB (Tu et al. 2019, Bioinformatics): 68 N-cycle gene (sub)families,
#      8 processes, 100 % clustered sequences incl. homologs (anti false-positive)
#    PCycDB v1.1 (Zeng et al. 2022, Microbiome): 139 P-cycle gene families,
#      10 processes, incl. homologs
#    KOfam HMM profiles (KEGG; Aramaki et al. 2020) for KO annotation of MAG genes
# ---------------------------------------------------------------------------
db_npcycle() {
  done_flag npcycle && return
  local d="${DB_DIR}/npcycle"
  fetch npcycle https://raw.githubusercontent.com/qichao1984/NCyc/master/data/NCyc_100.faa.gz "${d}/NCyc_100.faa.gz"
  fetch npcycle https://raw.githubusercontent.com/qichao1984/NCyc/master/data/id2gene.map "${d}/NCyc_id2gene.map"
  fetch npcycle https://github.com/ZengJiaxiong/Phosphorus-cycling-database/releases/download/untagged-5a0f44fdf33412c5d1d3/PCycDBv1.1.faa "${d}/PCycDBv1.1.faa"
  fetch npcycle https://github.com/ZengJiaxiong/Phosphorus-cycling-database/releases/download/untagged-5a0f44fdf33412c5d1d3/id2genemap.txt "${d}/PCycDB_id2gene.map"
  sed -i 's/\r$//' "${d}/NCyc_id2gene.map" "${d}/PCycDB_id2gene.map"
  run_in "$C_DIAMOND" diamond makedb --in "${d}/NCyc_100.faa.gz" -d "${d}/NCyc_100" --threads "$THREADS"
  run_in "$C_DIAMOND" diamond makedb --in "${d}/PCycDBv1.1.faa" -d "${d}/PCycDBv1.1" --threads "$THREADS"
  gzip -f "${d}/PCycDBv1.1.faa"
  # KOfam
  mkdir -p "${DB_DIR}/kofam"
  fetch npcycle https://www.genome.jp/ftp/db/kofam/profiles.tar.gz "${DB_DIR}/kofam/profiles.tar.gz"
  fetch npcycle https://www.genome.jp/ftp/db/kofam/ko_list.gz "${DB_DIR}/kofam/ko_list.gz"
  tar -xzf "${DB_DIR}/kofam/profiles.tar.gz" -C "${DB_DIR}/kofam" && rm -f "${DB_DIR}/kofam/profiles.tar.gz"
  gunzip -f "${DB_DIR}/kofam/ko_list.gz"
  mark_done npcycle
}

# ---------------------------------------------------------------------------
# Database sheet for nf-core/taxprofiler (written after downloads)
# ---------------------------------------------------------------------------
write_taxprofiler_sheet() {
  local s="${DB_DIR}/taxprofiler_databases.csv"
  {
    echo "tool,db_name,db_params,db_type,db_path"
    # Bracken implies a Kraken2 run on the same DB; the intermediate Kraken2 report
    # (all ranks, incl. kingdoms) is saved via --bracken_save_intermediatekraken2.
    # --confidence 0.05 trims spurious single-k-mer hits on a huge DB while keeping sensitivity;
    # set KRAKEN2_CONFIDENCE=0 to maximise (less specific) classification.
    local conf="${KRAKEN2_CONFIDENCE:-0.05}"
    done_flag kraken2 && echo "bracken,core_nt,--confidence ${conf};-r 150 -l S -t 10,short,${DB_DIR}/kraken2/core_nt_20251015"
    done_flag kraken2_pluspfp && echo "bracken,pluspfp,--confidence ${conf};-r 150 -l S -t 10,short,${DB_DIR}/kraken2/pluspfp_20261022"
    done_flag kaiju && echo "kaiju,nr_euk,-a greedy -e 3 -E 0.00001,short,${DB_DIR}/kaiju/kaiju_db_nr_euk_2023-05-10"
    done_flag metaphlan && echo "metaphlan,mpa_vJun23,,short,${DB_DIR}/metaphlan"
  } > "$s"
  log "wrote $s"; cat "$s"
}

list_modules() {
cat <<'EOF'
module            download   purpose
taxdump           0.08 GB    NCBI taxonomy (names, lineages)
kraken2           264 GB     Kraken2/Bracken core_nt: all domains incl. fungi, plants (wheat), human, viruses
kraken2_pluspfp   214 GB     OPTIONAL Kraken2 RefSeq PlusPFP (not in 'all')
kaiju             92 GB      Kaiju nr_euk (protein, sensitive) + fungi + viruses
metaphlan         ~20 GB     MetaPhlAn 4.1.1 vJun23_202403 (shared with HUMAnN)
sylph             ~32 GB     sylph: GTDB r232, Soil MAGs (SMAG), RefSeq fungi, TARA euk MAGs, IMG/VR viruses
hosts             ~9 GB      human T2T-CHM13v2.0 (FASTA + Bowtie2), wheat IWGSC v2.1 FASTA
hostindex         (build)    combined human+wheat minimap2 index (~80 GB RAM job)
mag               ~65 GB     GTDB-Tk r232, CheckM2, geNomad
humann            ~40 GB     HUMAnN 3.9 ChocoPhlAn, UniRef90, utility mapping
npcycle           ~2.8 GB    NCycDB, PCycDB v1.1 (N and P cycling genes) + KOfam HMMs
sheet            -          write taxprofiler_databases.csv from what is installed
EOF
}

main() {
  [[ $# -eq 0 ]] && { list_modules; exit 0; }
  for mod in "$@"; do
    case "$mod" in
      list) list_modules ;;
      all)  db_taxdump; db_hosts; db_npcycle; db_sylph; db_metaphlan; db_mag; db_humann; db_kaiju; db_kraken2; write_taxprofiler_sheet ;;
      taxdump|kraken2|kraken2_pluspfp|kaiju|metaphlan|sylph|hosts|hostindex|mag|humann|npcycle) "db_${mod}" ;;
      sheet) write_taxprofiler_sheet ;;
      *) echo "unknown module: $mod" >&2; list_modules; exit 1 ;;
    esac
  done
}
main "$@"
