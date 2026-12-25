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
REPO="$(cd "${HERE}/.." && pwd)"
source "${REPO}/config/project.env"
if [[ "${LOCAL_MODE:-0}" == "1" ]]; then          # one Linux computer: run_local.sh databases
  source "${REPO}/config/local.env"
  source "${REPO}/bin/local_resources.sh"
fi
if command -v module >/dev/null 2>&1; then
  for m in ${MODULES_TO_LOAD:-}; do module load "$m" 2>/dev/null || true; done
fi
# Which Kraken2 / Kaiju database (HPC default: the largest; local: chosen by RAM)
KRAKEN2_DB="${KRAKEN2_DB:-core_nt}"
KAIJU_DB="${KAIJU_DB:-nr_euk}"

mkdir -p "${DB_DIR}"
MANIFEST="${DB_DIR}/MANIFEST.tsv"
[[ -s "$MANIFEST" ]] || printf "module\tfile\turl\tdownloaded_utc\tbytes\tmd5\n" > "$MANIFEST"
THREADS="${SLURM_CPUS_PER_TASK:-${MAX_CPUS:-8}}"

log()  { printf '[%s] %s\n' "$(date -u +%FT%TZ)" "$*"; }
done_flag() { [[ -f "${DB_DIR}/.$1.done" ]]; }
mark_done() { touch "${DB_DIR}/.$1.done"; log "module $1 finished"; }
source "${REPO}/workflow/container.sh"   # run_in: Apptainer, Singularity or Docker

# On Lustre, spread very large files over several storage targets (faster loading of
# the 200+ GB Kraken2/Kaiju indexes). Applies to files created afterwards; no-op elsewhere.
stripe_big() { mkdir -p "$1"; command -v lfs >/dev/null 2>&1 && lfs setstripe -c "${LUSTRE_STRIPE_COUNT:-4}" "$1" 2>/dev/null || true; }

# archive_ok <file>: integrity test for compressed downloads (other files always pass)
archive_ok() {
  case "$1" in
    *.gz|*.tgz) gzip -t "$1" 2>/dev/null ;;
    *.zip)      unzip -tqq "$1" >/dev/null 2>&1 ;;
    *)          [[ -s "$1" ]] ;;
  esac
}

# get_url <url> <dest> [resume]   one download attempt, resumable
# A single HTTP stream to a distant server can be very slow (on Toubkal wget reached only
# ~100 KB/s on the Kaiju bucket while 16 parallel ranges reached tens of MB/s), so use
# aria2c with several connections when it is installed; otherwise fall back to wget.
get_url() {
  local url="$1" dest="$2" resume="${3:-1}"
  if command -v aria2c >/dev/null 2>&1; then
    local a=(-x "${DL_CONNECTIONS:-16}" -s "${DL_CONNECTIONS:-16}" -k 20M --file-allocation=none
             --summary-interval=60 --console-log-level=warn --retry-wait=30 -m 20 --timeout=60)
    [[ "$resume" == 1 ]] && a+=(-c)
    aria2c "${a[@]}" -d "$(dirname "$dest")" -o "$(basename "$dest")" "$url"
  else
    local w=(-q --show-progress --tries=20 --waitretry=30)
    [[ "$resume" == 1 ]] && w+=(-c)
    wget "${w[@]}" -O "$dest" "$url"
  fi
}

# fetch <module> <url> <dest-file>
fetch() {
  local mod="$1" url="$2" dest="$3"
  mkdir -p "$(dirname "$dest")"
  log "downloading $url"
  get_url "$url" "$dest" 1
  # A file-system hiccup (e.g. Lustre eviction) can leave a complete-looking but corrupt
  # archive that a resumed download would never fetch again: test it, and fetch it once more if bad.
  if ! archive_ok "$dest"; then
    log "corrupt download, fetching again: $dest"
    rm -f "$dest" "${dest}.aria2"
    get_url "$url" "$dest" 0
    archive_ok "$dest" || { log "ERROR: $dest is still corrupt after a fresh download"; return 1; }
  fi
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
# 2. Kraken2 + Bracken. KRAKEN2_DB chooses the index (all include Bracken files):
#    core_nt   NCBI core nt: bacteria, archaea, fungi, plants incl. wheat, protists,
#              animals incl. human, viruses       264 GB, ~270 GB RAM   (HPC default)
#    pluspfp   RefSeq bacteria, archaea, viruses, plasmid, human, UniVec, protozoa,
#              fungi, plant                       214 GB, ~230 GB RAM
#    pluspfp16 same content as pluspfp, capped to a 16 GB hash (lower sensitivity)
#              11 GB, 16 GB RAM
# ---------------------------------------------------------------------------
kraken2_file() {
  case "$1" in
    core_nt)   echo k2_core_nt_20251015 ;;
    pluspfp)   echo k2_pluspfp_20261022 ;;
    pluspfp16) echo k2_pluspfp_16_GB_20261022 ;;
    *) echo "unknown KRAKEN2_DB=$1 (core_nt | pluspfp | pluspfp16)" >&2; return 1 ;;
  esac
}
kraken2_dir() { local f; f=$(kraken2_file "$1") && echo "${DB_DIR}/kraken2/${f#k2_}"; }
db_kraken2() {
  local db="${1:-$KRAKEN2_DB}" f d
  done_flag "kraken2_${db}" && return
  f=$(kraken2_file "$db"); d=$(kraken2_dir "$db")
  stripe_big "${DB_DIR}/kraken2"; stripe_big "$d"
  fetch kraken2 "https://genome-idx.s3.amazonaws.com/kraken/${f}.tar.gz" "${DB_DIR}/kraken2/${f}.tar.gz"
  mkdir -p "$d"; tar -xzf "${DB_DIR}/kraken2/${f}.tar.gz" -C "$d"
  ls "$d"/hash.k2d "$d"/database150mers.kmer_distrib >/dev/null
  rm -f "${DB_DIR}/kraken2/${f}.tar.gz"
  mark_done "kraken2_${db}"
}
db_kraken2_pluspfp() { db_kraken2 pluspfp; }   # optional complement on the HPC

# ---------------------------------------------------------------------------
# 3. Kaiju (protein level — much more sensitive for novel soil taxa).
#    KAIJU_DB chooses the main index (RAM figures from the Kaiju download page):
#    nr_euk      NCBI nr: bacteria, archaea, viruses, fungi, microbial eukaryotes
#                82 GB, 204 GB RAM   (HPC default)
#    progenomes  proGenomes v3 representative bacteria/archaea + RefSeq viruses
#                66 GB, 102 GB RAM
#    refseq_ref  RefSeq representative bacteria/archaea + viruses   34 GB, 54 GB RAM
#    Fungi (6 GB RAM) and viruses subsets are always added; when the main index
#    is not nr_euk the fungi index is also profiled, so fungi are still covered.
# ---------------------------------------------------------------------------
kaiju_file() {
  case "$1" in
    nr_euk)     echo 2023/kaiju_db_nr_euk_2023-05-10 ;;
    progenomes) echo 2023/kaiju_db_progenomes_2023-05-25 ;;
    refseq_ref) echo 2024/kaiju_db_refseq_ref_2024-08-14 ;;
    fungi)      echo 2026/kaiju_db_fungi_2026-09-18 ;;
    viruses)    echo 2026/kaiju_db_viruses_2026-09-18 ;;
    *) echo "unknown KAIJU_DB=$1 (nr_euk | progenomes | refseq_ref)" >&2; return 1 ;;
  esac
}
kaiju_dir() { local f; f=$(kaiju_file "$1") && echo "${DB_DIR}/kaiju/$(basename "$f")"; }
db_kaiju() {
  local db="${1:-$KAIJU_DB}" x f name
  done_flag "kaiju_${db}" && return
  local base="https://kaiju-idx.s3.eu-central-1.amazonaws.com"
  stripe_big "${DB_DIR}/kaiju"
  for x in "$db" fungi viruses; do
    f=$(kaiju_file "$x"); name=$(basename "$f")
    [[ -s "${DB_DIR}/kaiju/${name}/nodes.dmp" ]] && continue
    fetch kaiju "${base}/${f}.tgz" "${DB_DIR}/kaiju/${name}.tgz"
    mkdir -p "${DB_DIR}/kaiju/${name}"
    tar -xzf "${DB_DIR}/kaiju/${name}.tgz" -C "${DB_DIR}/kaiju/${name}"
    rm -f "${DB_DIR}/kaiju/${name}.tgz"
  done
  mark_done "kaiju_${db}"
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
  # sylph-tax fetches many small metadata files; a server can answer 504 or stall forever.
  # Try 3 times, 30 min each. If it still fails, carry on with the other modules (sylph is
  # then not marked done, so the next run of this script tries the taxonomy again).
  local i
  for i in 1 2 3; do
    if RUN_TIMEOUT=30m run_in "$C_SYLPHTAX" sylph-tax download --download-to "${DB_DIR}/sylph/taxonomy/"; then
      mark_done sylph; return 0
    fi
    log "sylph-tax download failed (attempt $i of 3)"; sleep 60
  done
  log "WARNING: sylph taxonomy not downloaded; other modules continue. Re-run: bash db/download_databases.sh sylph"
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
  # T2T-CHM13v2.0 analysis set (UCSC chr names, chrY PARs masked) from the T2T consortium S3
  # bucket; NCBI GCA_009914755.4 is the same assembly but downloads far slower from some clusters.
  fetch hosts https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz "${d}/human/chm13v2.0.fna.gz"
  fetch hosts https://genome-idx.s3.amazonaws.com/bt/chm13v2.0.zip "${d}/human/chm13v2.0.zip"
  mkdir -p "${d}/human/bowtie2"; unzip -o -q "${d}/human/chm13v2.0.zip" -d "${d}/human/bowtie2"
  # flatten (zip contains a folder) so the directory holds the *.bt2 files directly
  find "${d}/human/bowtie2" -mindepth 2 -name '*.bt2' -exec mv {} "${d}/human/bowtie2/" \;
  rm -f "${d}/human/chm13v2.0.zip"
  fetch hosts https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63/fasta/triticum_aestivum/dna/Triticum_aestivum.IWGSC.dna.toplevel.fa.gz "${d}/wheat/IWGSC_v2.1.toplevel.fa.gz"
  mark_done hosts
}

# Combined reference with genome prefixes in sequence names, and minimap2 index.
# Needs ~ 80 GB RAM with one 40G part (HPC). On smaller computers HOSTINDEX_PART (set by
# bin/local_resources.sh) splits the index into parts; step 3 merges them with --split-prefix.
db_hostindex() {
  done_flag hostindex && return
  done_flag hosts || db_hosts
  local d="${DB_DIR}/hosts"
  log "building combined human+wheat reference"
  { zcat "${d}/human/chm13v2.0.fna.gz" | sed 's/^>/>HUMAN__/' ;
    zcat "${d}/wheat/IWGSC_v2.1.toplevel.fa.gz" | sed 's/^>/>WHEAT__/' ; } > "${d}/human_wheat.fa"
  run_in "$C_MINIMAP2" minimap2 -x sr -I "${HOSTINDEX_PART:-40G}" -t "$THREADS" -d "${d}/human_wheat.sr.mmi" "${d}/human_wheat.fa"
  rm -f "${d}/human_wheat.fa"
  mark_done hostindex
}

# ---------------------------------------------------------------------------
# 7. MAG databases: GTDB-Tk r232 (60.8 GB), CheckM2 (~3 GB), geNomad (~1.5 GB)
# ---------------------------------------------------------------------------
db_mag() {
  done_flag mag && return
  if [[ "${RUN_GTDBTK:-true}" == "true" ]]; then
    if [[ ! -d "$(ls -d "${DB_DIR}"/gtdbtk/release* 2>/dev/null | head -1)" ]]; then
      fetch mag https://data.gtdb.aau.ecogenomic.org/releases/release232/232.0/auxillary_files/gtdbtk_package/full_package/gtdbtk_r232_data.tar.gz "${DB_DIR}/gtdbtk/gtdbtk_r232_data.tar.gz"
      tar -xzf "${DB_DIR}/gtdbtk/gtdbtk_r232_data.tar.gz" -C "${DB_DIR}/gtdbtk"
      rm -f "${DB_DIR}/gtdbtk/gtdbtk_r232_data.tar.gz"
    fi
  else
    log "RUN_GTDBTK=false: GTDB-Tk database skipped (MAG taxonomy can be added later on a larger machine)"
  fi
  mkdir -p "${DB_DIR}/checkm2" "${DB_DIR}/genomad"
  ls "${DB_DIR}"/checkm2/*/uniref100.KO.1.dmnd >/dev/null 2>&1 || \
    run_in docker://quay.io/biocontainers/checkm2:1.1.0--pyhdfd78af_2 checkm2 database --download --path "${DB_DIR}/checkm2"
  [[ -d "${DB_DIR}/genomad/genomad_db" ]] || \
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
  # --confidence 0.05 trims spurious single-k-mer hits on a huge DB while keeping sensitivity;
  # set KRAKEN2_CONFIDENCE=0 to maximise (less specific) classification.
  # KRAKEN2_MMAP=1 (set automatically when the hash does not fit in RAM) reads it from disk.
  local conf="${KRAKEN2_CONFIDENCE:-0.05}" mm="" k ka
  [[ "${KRAKEN2_MMAP:-0}" == "1" ]] && mm=" --memory-mapping"
  {
    echo "tool,db_name,db_params,db_type,db_path"
    # Bracken implies a Kraken2 run on the same DB; the intermediate Kraken2 report
    # (all ranks, incl. kingdoms) is saved via --bracken_save_intermediatekraken2.
    for k in core_nt pluspfp pluspfp16; do
      done_flag "kraken2_${k}" && echo "bracken,${k},--confidence ${conf}${mm};-r 150 -l S -t 10,short,$(kraken2_dir "$k")"
    done
    for ka in nr_euk progenomes refseq_ref; do
      done_flag "kaiju_${ka}" && echo "kaiju,${ka},-a greedy -e 3 -E 0.00001,short,$(kaiju_dir "$ka")"
    done
    # fungi at protein level when the main Kaiju index has no eukaryotes
    if ! done_flag kaiju_nr_euk && [[ -s "$(kaiju_dir fungi)/nodes.dmp" ]]; then
      echo "kaiju,kaiju_fungi,-a greedy -e 3 -E 0.00001,short,$(kaiju_dir fungi)"
    fi
    done_flag metaphlan && echo "metaphlan,mpa_vJun23,,short,${DB_DIR}/metaphlan"
  } > "$s"
  log "wrote $s"; cat "$s"
}

list_modules() {
cat <<EOM
module            download   purpose
taxdump           0.08 GB    NCBI taxonomy (names, lineages)
kraken2           11-264 GB  Kraken2/Bracken, index KRAKEN2_DB=${KRAKEN2_DB}
                             (core_nt 264 GB | pluspfp 214 GB | pluspfp16 11 GB)
kraken2_pluspfp   214 GB     OPTIONAL extra Kraken2 RefSeq PlusPFP (not in 'all')
kaiju             40-90 GB   Kaiju, index KAIJU_DB=${KAIJU_DB} (nr_euk | progenomes | refseq_ref) + fungi + viruses
metaphlan         ~20 GB     MetaPhlAn 4.1.1 vJun23_202403 (shared with HUMAnN)
sylph             ~32 GB     sylph: GTDB r232, Soil MAGs (SMAG), RefSeq fungi, TARA euk MAGs, IMG/VR viruses
hosts             ~9 GB      human T2T-CHM13v2.0 (FASTA + Bowtie2), wheat IWGSC v2.1 FASTA
hostindex         (build)    combined human+wheat minimap2 index (part size ${HOSTINDEX_PART:-40G})
mag               ~65 GB     GTDB-Tk r232 (if RUN_GTDBTK=${RUN_GTDBTK:-true}), CheckM2, geNomad
humann            ~40 GB     HUMAnN 3.9 ChocoPhlAn, UniRef90, utility mapping
npcycle           ~2.8 GB    NCycDB, PCycDB v1.1 (N and P cycling genes) + KOfam HMMs
sheet            -          write taxprofiler_databases.csv from what is installed
EOM
}

main() {
  [[ $# -eq 0 ]] && { list_modules; exit 0; }
  for mod in "$@"; do
    case "$mod" in
      list) list_modules ;;
      all)  db_taxdump; db_hosts; db_npcycle; db_sylph; db_metaphlan; db_mag; db_humann; db_kaiju; db_kraken2
            [[ "${LOCAL_MODE:-0}" == "1" ]] && db_hostindex     # on the HPC: separate job (needs more RAM)
            write_taxprofiler_sheet ;;
      taxdump|kraken2|kraken2_pluspfp|kaiju|metaphlan|sylph|hosts|hostindex|mag|humann|npcycle) "db_${mod}" ;;
      sheet) write_taxprofiler_sheet ;;
      *) echo "unknown module: $mod" >&2; list_modules; exit 1 ;;
    esac
  done
}
main "$@"
