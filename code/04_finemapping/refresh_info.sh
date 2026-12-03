#!/bin/bash
# Refresh the derived info/bf_protein tables after clean/clump/finemap changes.
# (It used to submit LDSC h2 for bf2 protein too; LDSC is pheno-only now -- see
# code/postgwas/ldsc/README.md -- so that job could only fail.)
#
# This is the entry point for the refresh; there is no other wrapper. Analyses that
# consume these tables are run separately (docs/pipeline_deps.md).
#
# Usage:
#   bash code/04_finemapping/refresh_info.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
POSTGWAS_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
REPO_DIR="$(cd "${SCRIPT_DIR}/../../.." && pwd)"
RSCRIPT="${RSCRIPT:-$HOME/miniforge3/envs/gwas/bin/Rscript}"
INFO_DIR="${REPO_DIR}/info/bf_protein"
LOG_DIR="${LOG_DIR:-${SCRIPT_DIR}/log/refresh_info}"

usage() {
  cat <<'USAGE'
Usage: bash code/04_finemapping/refresh_info.sh
  Refresh info/bf_protein/clump_lead_pqtl.csv.gz and finemap_lead_snps.csv.
USAGE
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "ERROR: unknown option: $1" >&2
      usage >&2
      exit 2
      ;;
  esac
  shift
done

log() { echo "[$(date '+%H:%M:%S')] $*"; }

# R can exit 0 having written nothing, so every step is checked against the file
# it is supposed to produce rather than against its exit status alone.
assert_file() {
  if [[ ! -s "$1" ]]; then
    echo "ERROR: expected output is missing or empty: $1" >&2
    exit 1
  fi
}

if [[ ! -x "$RSCRIPT" ]]; then
  echo "ERROR: Rscript not found: $RSCRIPT" >&2
  exit 1
fi
mkdir -p "$LOG_DIR"

log "Refreshing clumped protein pQTL table ..."
"$RSCRIPT" "${POSTGWAS_DIR}/clump/06_collect_pqtl.R" \
  > "${LOG_DIR}/collect_protein_pqtl.log" 2>&1
assert_file "${INFO_DIR}/clump_lead_pqtl.csv.gz"

log "Refreshing fine-mapped credible-set table ..."
"$RSCRIPT" "${SCRIPT_DIR}/02_collect_lead_snps.R" protein \
  > "${LOG_DIR}/collect_lead_snps.log" 2>&1
assert_file "${INFO_DIR}/finemap_lead_snps.csv"

log "refresh_info.sh complete. Logs: ${LOG_DIR}"
