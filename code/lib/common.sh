# Shared bash helpers for code. Source with
#   source "<repo>/code/lib/common.sh"

GWAS_BASE="$HOME/db/shared_data/gwas"
LD_REF="$HOME/db/shared_data/ref_geno/1kg_v3/EUR"
CLUMP_SUBDIR="output_5e-8Pthres_1000kb_0.01r2"

fm_clean_file() {
  local dir=$1 trait=$2 f tissue
  f="$dir/$trait.tsv.gz"
  if [[ ! -e "$f" && "$trait" == *_ENSG* ]]; then
    tissue=${trait%%_ENSG*}
    f="$dir/$tissue/${trait#"${tissue}_"}.tsv.gz"
  fi
  printf '%s\n' "$f"
}

fm_is_current() {
  local out=$1 clumped=$2 clean=$3
  if [[ "${FORCE:-0}" == 1 || ! -e "$out" || ! -e "$clean" ]]; then return 1; fi
  local t; t=$(stat -c %Y "$out")
  [[ $(stat -c %Y "$clumped") -le $t && $(stat -c %Y "$clean") -le $t ]]
}
