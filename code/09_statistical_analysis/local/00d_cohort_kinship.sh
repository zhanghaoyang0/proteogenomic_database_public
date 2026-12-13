#!/usr/bin/env bash
# LOCAL (individual-level genotypes). Relatedness between and within BioFINDER-1 and BioFINDER-2
# (Methods, Study participants; co-author review 1208-C8). Stage 2 removes one of each pair with
# KING > 0.2 within a cohort; nothing removes relatives across cohorts, so BF1 replication is not
# fully independent of BF2 discovery. KING-robust kinship on LD-pruned common SNPs (biallelic,
# same ID and alleles in both cohorts, MAF >= 0.05 and missingness <= 2% in each, high-LD regions
# excluded, r2 < 0.1) of the QC'd genotyped participants of both cohorts.
# Writes counts only (no participant rows):
#   output/00d_cohort_kinship.csv   pairs (between / within bf1 / within bf2), degree, n
# Work files (sample-level) stay in ~/db/secure_data/tmp/king_bf1_bf2_20261208/; a kept
# keep.snps there is reused (delete the folder to recompute from scratch).
# Usage (Mac, repo root, plink2 on PATH):
#   bash code/09_statistical_analysis/local/00d_cohort_kinship.sh
set -euo pipefail

OUT="$(pwd)/output/00d_cohort_kinship.csv"
[ -d "$(dirname "$OUT")" ] || { echo "ERROR: run from the repo root"; exit 1; }

A=$HOME/db/secure_data/bf/array
W=$HOME/db/secure_data/tmp/king_bf1_bf2_20261208
command -v plink2 >/dev/null || { echo "ERROR: plink2 not on PATH"; exit 1; }
for c in bf1 bf2; do [ -s "$A/$c/imputed_qc/${c}_hg19.pgen" ] || { echo "ERROR: missing $c pfile"; exit 1; }; done
mkdir -p "$W"; cd "$W"
echo "plink2: $(plink2 --version | head -1)"

if [ -s keep.snps ]; then
  echo "== keep.snps from the previous run reused ($(wc -l < keep.snps) SNPs)"
else
echo "== $(date '+%F %T') common SNPs (biallelic SNP, same ID and alleles in both, MAF >= 0.05 in each)"
for c in bf1 bf2; do
  plink2 --pfile "$A/$c/imputed_qc/${c}_hg19" --snps-only just-acgt --max-alleles 2 --maf 0.05 \
    --geno 0.02 --autosome --write-snplist --out "$c.snps" > "$c.snps.log1" 2>&1
  awk 'NR == FNR { k[$1]; next } !/^#/ && ($3 in k) { print $3, $4, $5 }' "$c.snps.snplist" \
    <(grep -v "^##" "$A/$c/imputed_qc/${c}_hg19.pvar") | LC_ALL=C sort > "$c.alleles"
done
LC_ALL=C join bf1.alleles bf2.alleles | awk '$2 == $4 && $3 == $5 { print $1 }' > common.snps
echo "  common SNPs: $(wc -l < common.snps)"
[ "$(wc -l < common.snps)" -gt 100000 ] || { echo "ERROR: too few common SNPs"; exit 1; }

echo "== $(date '+%F %T') prune each cohort on the common set, keep SNPs pruned-in in both"
for c in bf1 bf2; do
  plink2 --pfile "$A/$c/imputed_qc/${c}_hg19" --extract common.snps \
    --exclude range "$HOME/db/shared_data/ref_geno/1kg_v3/highld_hg19.range" \
    --indep-pairwise 200 50 0.1 --out "$c.prune" > "$c.prune.log1" 2>&1
done
LC_ALL=C sort bf1.prune.prune.in > a; LC_ALL=C sort bf2.prune.prune.in > b; LC_ALL=C comm -12 a b > keep.snps; rm a b
echo "  pruned SNPs used: $(wc -l < keep.snps)"
[ "$(wc -l < keep.snps)" -gt 20000 ] || { echo "ERROR: too few pruned SNPs"; exit 1; }

fi

echo "== $(date '+%F %T') merge by sample (python; plink2 a5 cannot merge samples) and KING"
for c in bf1 bf2; do
  plink2 --pfile "$A/$c/imputed_qc/${c}_hg19" --extract keep.snps --make-bed --out "$c.k" > "$c.k.log1" 2>&1
done
python3 - <<'EOF'
import numpy as np
def read(p):
    bim = [l.split()[1:2] + l.split()[3:6] for l in open(p + ".bim")]
    fam = [l.split() for l in open(p + ".fam")]
    n, m = len(fam), len(bim); b = (n + 3) // 4
    raw = np.fromfile(p + ".bed", dtype=np.uint8)
    assert raw[:3].tolist() == [0x6c, 0x1b, 0x01] and raw.size == 3 + m * b, p
    a = raw[3:].reshape(m, b)
    codes = ((a[:, :, None] >> np.array([0, 2, 4, 6], dtype=np.uint8)) & 3).reshape(m, b * 4)[:, :n]
    return bim, fam, codes
b1, f1, g1 = read("bf1.k"); b2, f2, g2 = read("bf2.k")
assert b1 == b2, "variant lists differ between cohorts"
g = np.concatenate([g1, g2], axis=1); n = g.shape[1]; b = (n + 3) // 4
g = np.pad(g, ((0, 0), (0, b * 4 - n))).reshape(g.shape[0], b, 4).astype(np.uint8)
packed = (g[:, :, 0] | (g[:, :, 1] << 2) | (g[:, :, 2] << 4) | (g[:, :, 3] << 6)).astype(np.uint8)
with open("merged.bed", "wb") as o:
    o.write(bytes([0x6c, 0x1b, 0x01])); o.write(packed.tobytes())
with open("merged.fam", "w") as o:
    for c, fam in (("bf1", f1), ("bf2", f2)):
        for r in fam: o.write("\t".join([c, r[1]] + r[2:]) + "\n")
open("merged.bim", "w").write(open("bf1.k.bim").read())
print(f"  merged: {g.shape[0]} SNPs, {len(f1)} bf1 + {len(f2)} bf2 samples")
EOF
plink2 --bfile merged --make-king-table --king-table-filter 0.0442 --out king > king.log1 2>&1
[ -s king.kin0 ] || { echo "ERROR: no king.kin0"; tail -5 king.log; exit 1; }

echo "== $(date '+%F %T') pairs with kinship > 0.0442, counts only -> $OUT"
awk 'NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
     { f1 = $h["#FID1"]; f2 = $h["FID2"]; k = $h["KINSHIP"]
       w = (f1 == f2) ? "within " f1 : "between bf1 and bf2"
       cl = k > 0.354 ? "duplicate" : k > 0.177 ? "first-degree" : k > 0.0884 ? "second-degree" : "third-degree"
       n[w "," cl]++ }
     END { print "pairs,degree,n"; for (x in n) print x "," n[x] }' king.kin0 > "$OUT.tmp"
{ head -1 "$OUT.tmp"; tail -n +2 "$OUT.tmp" | LC_ALL=C sort; } > "$OUT"; rm "$OUT.tmp"
grep -q '^between bf1 and bf2,duplicate,' "$OUT" || { echo "ERROR: no between-cohort duplicates counted; check king.kin0"; exit 1; }
sed 's/^/  /' "$OUT"
echo "  samples: bf1 $(wc -l < bf1.k.fam), bf2 $(wc -l < bf2.k.fam)"
echo "== $(date '+%F %T') DONE"
