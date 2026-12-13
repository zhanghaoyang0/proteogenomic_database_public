#!/bin/bash
# Section 3 of 07_annotation.R: Ensembl VEP on the VCF that Sections 1-2 write
# (leadsnp_for_vep.vcf, REF = NEA, ALT = EA), into the table Section 4 reads.
# Usage: bash 07_annotation_vep.sh <in.vcf> <out.txt>
# Run it between the two passes of 07_annotation.R.
# Needs VEP 107 (cluster modules GCC/11.3.0, VEP/107) and its GRCh37 cache.
set -euo pipefail
VCF=$1
OUT=$2
[[ -f "$VCF" ]] || { echo "ERROR: no VCF $VCF" >&2; exit 1; }
if [[ -f "$OUT" ]]; then
  echo "VEP output already exists, skipping VEP: $OUT"
  exit 0
fi
module load GCC/11.3.0
module load VEP/107
# One consequence per variant: MANE Select first, then canonical, APPRIS, TSL, biotype,
# consequence rank and transcript length (--pick_order).
vep --cache --offline --dir_cache $HOME/db/shared_data/ref_geno/vep \
  --species homo_sapiens --assembly GRCh37 \
  --force_overwrite --no_stats \
  --mane_select --symbol --nearest symbol --biotype \
  --pick --pick_order mane,canonical,appris,tsl,biotype,rank,length \
  --flag_pick \
  -i "$VCF" -o "$OUT"
[[ -s "$OUT" ]] || { echo "ERROR: VEP wrote no output to $OUT" >&2; exit 1; }
