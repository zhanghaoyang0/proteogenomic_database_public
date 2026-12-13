#!/bin/bash
# Pulls from the ADSP FunGen xQTL pQTL release (NG00184.v1, full summary statistics) the rows
# for the rsID|gene pairs that 04d_brain_pqtl.R pass 1 lists, and the proteins each brain
# cohort measured. The tar is unpacked on node-local scratch ($SNIC_TMP, else
# $TMPDIR), which Slurm clears at job end; elsewhere set TMPDIR to a scratch directory.
# Usage (repo root): bash code/09_statistical_analysis/04d_brain_pqtl_extract.sh
#   on the cluster through its Slurm wrapper: sbatch code/09_statistical_analysis/04d_brain_pqtl_extract.sbatch
#   NCPU  parallel files (default: SLURM_CPUS_PER_TASK, else 4)
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"

TAR=$HOME/db/shared_data/gwas/fungen_xqtl/raw/ADSP_FunGen_xQTL.v1.pQTL.all.tar
PAIRS=tmp/proteogenomic_database/04d_brain_pairs.txt
AWK=code/09_statistical_analysis/lib/brain_pqtl_filter.awk
OUT_DIR=output
for f in "$TAR" "$PAIRS" "$AWK"; do [ -s "$f" ] || { echo "missing: $f" >&2; exit 1; }; done

W=${SNIC_TMP:-${TMPDIR:?no node-local tmp}}/brain_pqtl
P=$W/parts
mkdir -p "$P"
echo "$(date) unpacking $TAR"
tar -xf "$TAR" -C "$W" --wildcards '*_all.*.bed.gz'
n=$(find "$W" -name "*.bed.gz" | wc -l)
[ "$n" -eq 132 ] || { echo "expected 132 bed.gz files, got $n" >&2; exit 1; }

export PAIRS AWK P
find "$W" -name "*.bed.gz" | xargs -P "${SLURM_CPUS_PER_TASK:-${NCPU:-4}}" -I{} bash -c '
  set -euo pipefail
  f={}; b=$(basename "$f" .bed.gz); c=$(echo "$b" | cut -d. -f2)
  zcat "$f" | awk -v pairs="$PAIRS" -v cohort="$c" -v protfile="$P/prot_$b.txt" -f "$AWK" > "$P/hits_$b.tsv"'
nh=$(ls "$P"/hits_*.tsv | wc -l); np=$(ls "$P"/prot_*.txt | wc -l)
[ "$nh" -eq 132 ] && [ "$np" -eq 132 ] || { echo "parts missing: $nh hits, $np protein lists" >&2; exit 1; }

cat "$P"/hits_*.tsv | sort -u | gzip > "$OUT_DIR/04d_brain_pqtl_hits.tsv.gz"
cat "$P"/prot_*.txt | sort -u | gzip > "$OUT_DIR/04d_brain_pqtl_tested.tsv.gz"
echo "$(date) $(zcat "$OUT_DIR/04d_brain_pqtl_hits.tsv.gz" | wc -l) brain rows," \
     "$(zcat "$OUT_DIR/04d_brain_pqtl_tested.tsv.gz" | wc -l) cohort x protein measured"
