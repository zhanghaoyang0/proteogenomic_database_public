#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

DATASET="bf1_hg19"
INPUT_TYPE="bfile"
INPUT_PREFIX="${HOME}/db/secure_data/bf/array/bf1/raw/BioFINDER1RAWDATA/GSP_2018-054-biofinder"
OUT_DIR="${HOME}/db/secure_data/bf/array/bf1/for_impute"

source "${SCRIPT_DIR}/lib/qc_hg19.sh"
run_preimpute_qc
