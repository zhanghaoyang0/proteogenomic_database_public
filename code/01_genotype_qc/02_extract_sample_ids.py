#!/usr/bin/env python3
"""Extract the identity columns of the BF phenotype exports into a small table.

Writes ~/db/secure_data/bf/pheno/clean/bf_pheno_ids.csv: one row per Study x sid
x Visit, only the id, study, visit, age/sex/APOE and main date columns (ID_COLS),
read from the domain exports through code/02_protein_qc/utils/bf_pheno.py (as text, so sample
ids keep their exact form). ID and sample-identity checks (sid aliases, sample ids,
WGS/array keys) read this instead of the exports. Regenerable; rerun when an
export is added or replaced (utils/bf_pheno.py EXPORTS).

Rows without Study, sid or Visit are not in it (read_pheno leaves them out); they carry
no linking id, only uid, data_index, subject_id and imaging dates.

The log carries counts only: rows, sids, filled cells per column, and for the
cross-person ids (aid, mid, subject_id) how many values are shared by more than
one sid -- the sign that a column links sids of one person.

Usage:
  python3 code/01_genotype_qc/02_extract_sample_ids.py > log/00_extract_ids.log 2>&1
  (--out-dir DIR to write elsewhere, e.g. to compare with the current table)
"""
import argparse
import os
import sys
from os.path import expanduser

code_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "02_protein_qc"))
if code_dir not in sys.path:
    sys.path.insert(0, code_dir)

from utils.bf_pheno import read_pheno

OUT_DIR = "~/db/secure_data/bf/pheno/clean"
OUT_NAME = "bf_pheno_ids.csv"
ID_COLS = [
    "uid", "Study", "MetaStudy", "sid", "Visit", "visit_date", "data_index",
    "aid", "mid", "subject_id", "OBARCODE", "blood_sample_id", "blood_sample_id_pc", "csf_sample_id",
    "age", "gender_baseline_variable", "apoe_genotype_baseline_variable", "excluded", "reason_missing",
    "blood_sample_date", "csf_date", "proc_mri_date", "proc_flutemetamol_pet_date",
]
LINK_COLS = ["aid", "mid", "subject_id", "OBARCODE", "blood_sample_id", "csf_sample_id"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", default=OUT_DIR)
    args = parser.parse_args()

    df = read_pheno(ID_COLS, as_str=True)[ID_COLS]

    print(f"rows {len(df)}; sids {df['sid'].nunique()}; "
          f"sids per Study: {df.groupby('Study', dropna=False)['sid'].nunique().to_dict()}")
    print("filled cells per column:", {c: int(df[c].notna().sum()) for c in ID_COLS})
    print("values shared by more than one sid (a cross-person link if > 0):")
    for c in LINK_COLS:
        v = df[["sid", c]].dropna().drop_duplicates()
        per = v.groupby(c)["sid"].nunique()
        print(f"  {c:<16} distinct values {len(per):>6}; on >1 sid {int((per > 1).sum()):>5}; "
              f"max sids per value {int(per.max()) if len(per) else 0}")

    out_dir = expanduser(args.out_dir)
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, OUT_NAME)
    df.to_csv(out_path, index=False)
    if not os.path.exists(out_path):
        sys.exit(f"ERROR: {out_path} not written")
    print(f"written: {out_path} ({len(df)} rows x {df.shape[1]} columns, "
          f"{os.path.getsize(out_path) / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
