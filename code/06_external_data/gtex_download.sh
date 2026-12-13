#!/bin/bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MANIFEST="${SCRIPT_DIR}/../../info/gtex/datasets.csv"
BASE_URL="https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats"
RAW_DIR="${HOME}/db/shared_data/gwas/gtex/raw"
mkdir -p "${RAW_DIR}"
cd "${RAW_DIR}"

[ -f "${MANIFEST}" ] || { echo "Missing manifest: ${MANIFEST}" >&2; exit 1; }

tail -n +2 "${MANIFEST}" | while IFS=, read -r qtd qts sample_group tissue_label sample_size; do
  url="${BASE_URL}/${qts}/${qtd}/${qtd}.all.tsv.gz"
  echo "==> ${sample_group} (${qtd})"
  wget -c "${url}"
  wget -c "${url}.tbi"
done

echo "Done. Per-dataset {QTD}.all.tsv.gz under ${RAW_DIR}"
