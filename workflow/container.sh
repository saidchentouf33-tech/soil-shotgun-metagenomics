# Container helper shared by workflow/common.sh and db/download_databases.sh.
# CONTAINER_ENGINE = apptainer | singularity | docker   (default: first one found)
#
#   run_in <image> <command> [args...]
# Images are written as docker://quay.io/... (Apptainer/Singularity pull them and
# convert); for Docker the docker:// prefix is removed.
# The project folders (RAW_DIR, OUT_DIR, DB_DIR, WORK_DIR, REPO) are mounted at
# the same paths inside the container, so every path works unchanged.

detect_container_engine() {
  if [[ -n "${CONTAINER_ENGINE:-}" ]]; then echo "$CONTAINER_ENGINE"; return; fi
  local e
  for e in apptainer singularity docker; do
    command -v "$e" >/dev/null 2>&1 && { echo "$e"; return; }
  done
  echo "none"
}
CONTAINER_ENGINE="$(detect_container_engine)"
export CONTAINER_ENGINE

run_in() {
  local img="$1"; shift
  # optional time limit for this one call, e.g. RUN_TIMEOUT=30m run_in ...
  local t=(); [[ -n "${RUN_TIMEOUT:-}" ]] && t=(timeout "$RUN_TIMEOUT")
  local d binds=()
  for d in "${RAW_DIR:-}" "${OUT_DIR:-}" "${DB_DIR:-}" "${WORK_DIR:-}" "${REPO:-}"; do
    # bind the real path: a path through a symbolic link would be broken inside the container
    [[ -n "$d" && -d "$d" ]] && binds+=("$(readlink -f "$d")")
  done
  case "$CONTAINER_ENGINE" in
    apptainer|singularity)
      local b=(); for d in "${binds[@]}"; do b+=(-B "$d"); done
      "${t[@]}" "$CONTAINER_ENGINE" exec "${b[@]}" "$img" "$@" ;;
    docker)
      local v=(); for d in "${binds[@]}"; do v+=(-v "$d:$d"); done
      local e=(-e HOME=/tmp)
      [[ -n "${SYLPH_TAXONOMY_CONFIG:-}" ]] && e+=(-e "SYLPH_TAXONOMY_CONFIG=${SYLPH_TAXONOMY_CONFIG}")
      "${t[@]}" docker run --rm -i -u "$(id -u):$(id -g)" "${v[@]}" "${e[@]}" -w "${PWD}" "${img#docker://}" "$@" ;;
    *)
      echo "ERROR: no container engine (install Apptainer or Docker; see docs/LOCAL.md)" >&2; return 1 ;;
  esac
}

# nf-core profile matching the engine
nf_container_profile() {
  case "$CONTAINER_ENGINE" in
    apptainer) echo apptainer ;; singularity) echo singularity ;; docker) echo docker ;;
    *) echo "ERROR: no container engine" >&2; return 1 ;;
  esac
}
