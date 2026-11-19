# Detect the computer's resources and choose databases that fit in its RAM.
# Sourced (after config/local.env) by run_local.sh, workflow/common.sh and
# db/download_databases.sh when LOCAL_MODE=1. Explicit settings always win.

_ram_total_gb=$(awk '/MemTotal/{printf "%d", $2/1024/1024}' /proc/meminfo 2>/dev/null || echo 0)
_cpus=$(nproc 2>/dev/null || echo 4)
export LOCAL_RAM_TOTAL_GB="${_ram_total_gb}"
export MAX_CPUS="${LOCAL_CPUS:-${_cpus}}"
_mem=$(( ${LOCAL_MEMORY_GB:-$(( _ram_total_gb - 8 ))} ))
(( _mem < 4 )) && _mem=4
export LOCAL_MEMORY_GB="${_mem}"
export MAX_MEMORY="${_mem}.GB"
export MAX_TIME="30.d"
export NF_CONFIG="${REPO_DIR}/conf/local.config"
export NXF_OPTS="${NXF_OPTS:--Xms1g -Xmx4g}"

# --- database tier ------------------------------------------------------------------
if [[ "${DB_TIER:-auto}" == "auto" ]]; then
  if   (( _ram_total_gb >= 288 )); then DB_TIER=full
  elif (( _ram_total_gb >= 248 )); then DB_TIER=large
  elif (( _ram_total_gb >= 120 )); then DB_TIER=medium
  elif (( _ram_total_gb >=  60 )); then DB_TIER=small
  else DB_TIER=too_small; fi
fi
export DB_TIER
case "$DB_TIER" in
  full)   _k=core_nt;   _j=nr_euk;     _g=true  ;;
  large)  _k=pluspfp;   _j=nr_euk;     _g=true  ;;
  medium) _k=pluspfp16; _j=progenomes; _g=true  ;;
  small)  _k=pluspfp16; _j=refseq_ref; _g=false ;;
  *)      _k=pluspfp16; _j=refseq_ref; _g=false ;;
esac
export KRAKEN2_DB="${KRAKEN2_DB:-$_k}"
export KAIJU_DB="${KAIJU_DB:-$_j}"
export KAIJU_DB_NAME="${KAIJU_DB}"
export RUN_GTDBTK="${RUN_GTDBTK:-$_g}"

# minimap2 human+wheat index: bases per index part (RAM ~ 4-5 bytes per base)
if   (( _ram_total_gb >= 96 )); then export HOSTINDEX_PART="${HOSTINDEX_PART:-40G}"
elif (( _ram_total_gb >= 48 )); then export HOSTINDEX_PART="${HOSTINDEX_PART:-8G}"
else export HOSTINDEX_PART="${HOSTINDEX_PART:-4G}"; fi

# Kraken2 reads its hash table from disk instead of RAM when it does not fit
_need_k2=$(case "$KRAKEN2_DB" in core_nt) echo 270;; pluspfp) echo 230;; *) echo 16;; esac)
if (( _need_k2 > _mem )); then export KRAKEN2_MMAP=1; else export KRAKEN2_MMAP="${KRAKEN2_MMAP:-0}"; fi
unset _ram_total_gb _cpus _mem _k _j _g _need_k2
