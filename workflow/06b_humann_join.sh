#!/usr/bin/env bash
# Join per-sample HUMAnN outputs, normalise to copies per million (CPM) and
# regroup gene families to functional categories (KEGG Orthology, EC, Pfam, GO).
#   bash workflow/06b_humann_join.sh      (or sbatch --wrap)
REPO_DIR_OVERRIDE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export REPO_DIR_OVERRIDE
source "${REPO_DIR_OVERRIDE}/workflow/common.sh"
H="${OUT_DIR}/06_humann"; J="${H}/joined"; mkdir -p "$J"
U="${DB_DIR}/humann/utility_mapping"

for t in genefamilies pathabundance pathcoverage; do
  run_in "$C_HUMANN" humann_join_tables -i "$H" -o "${J}/${t}.tsv" --file_name "$t" --search-subdirectories
done
run_in "$C_HUMANN" humann_renorm_table -i "${J}/genefamilies.tsv" -o "${J}/genefamilies_cpm.tsv" --units cpm --update-snames
run_in "$C_HUMANN" humann_renorm_table -i "${J}/pathabundance.tsv" -o "${J}/pathabundance_cpm.tsv" --units cpm --update-snames

for g in ko level4ec pfam go; do
  case $g in
    ko) m="${U}/map_ko_uniref90.txt.gz" ;;
    level4ec) m="${U}/map_level4ec_uniref90.txt.gz" ;;
    pfam) m="${U}/map_pfam_uniref90.txt.gz" ;;
    go) m="${U}/map_go_uniref90.txt.gz" ;;
  esac
  [[ -s "$m" ]] || { log "skip $g (no $m)"; continue; }
  run_in "$C_HUMANN" humann_regroup_table -i "${J}/genefamilies_cpm.tsv" -c "$m" -o "${J}/${g}_cpm.tsv"
  run_in "$C_HUMANN" humann_split_stratified_table -i "${J}/${g}_cpm.tsv" -o "$J"
done
run_in "$C_HUMANN" humann_split_stratified_table -i "${J}/pathabundance_cpm.tsv" -o "$J"
log "joined tables in $J"
