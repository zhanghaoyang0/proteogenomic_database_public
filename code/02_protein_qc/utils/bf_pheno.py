#!/usr/bin/env python3
"""Read BioFINDER phenotype columns from the domain exports, merged into one table.

The database is exported one domain at a time (info/bf_pheno/README.md). Ask for
columns by name; each is looked up in the exports' column indexes
(info/bf_pheno/<export>_columns.tsv), read from the one export that holds it, and
the exports are outer-joined on Study x sid x Visit.

    from utils.bf_pheno import read_pheno, export_dir
    df = read_pheno(["age", "gender_baseline_variable", "tnic_cho_com_I_VI"])

Why the join is not on `uid`: the PET exports end uid in <visit>_<k> (0_0; 0_1 is an
extra row), the CSF, clinical, blood and ratings exports in <visit>, and about 13,700
rows differ beyond that. Study, sid and Visit agree across
exports once Visit is read as a number (0.0 and 0 are the same visit).

Rows without Study, sid or Visit (the extra rows) are left out, and so is one of each
pair of exact duplicate rows; any other repeated key stops the read.
"""
import glob
import os
import sys
from os.path import expanduser

import pandas as pd

RAW_DIR = expanduser("~/db/secure_data/bf/pheno/raw")
INDEX_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", "info", "bf_pheno"))

EXPORTS = {
    "clinical": "haoyang__20261123_235629_clinical",
    "CSF": "haoyang__20261123_142606_CSF",
    "blood": "haoyang__20261124_141655_blood",
    "imaging_ratings": "haoyang__20261207_102938_imaging_ratings",
    "amyloidPET": "haoyang__20261209_173511_amyloidPET",
    "tauPET": "haoyang__20261214_145504_tauPET",
    "MRI": "haoyang__20261028_143851_MRI",
}
KEY = ["Study", "sid", "Visit"]


def export_dir(domain):
    """Directory of one domain export, e.g. export_dir("tauPET") for its QC sheets."""
    return os.path.join(RAW_DIR, EXPORTS[domain])


def _data_file(d):
    hits = glob.glob(os.path.join(d, "*_x.csv")) or [
        p for p in glob.glob(os.path.join(d, "*.csv")) if "variable_descriptions" not in p]
    if len(hits) != 1:
        sys.exit(f"ERROR: expected one data csv in {d}, got {len(hits)}")
    return hits[0]


def _index(name):
    tsv = os.path.join(INDEX_DIR, f"{name}_columns.tsv")
    if not os.path.exists(tsv):
        sys.exit(f"ERROR: no column index {tsv}; run code/process_pheno/00_index_export.py")
    return pd.read_csv(tsv, sep="\t", usecols=["column", "description"], keep_default_na=False)


def _owners():
    """column -> the domain it is read from (first holder in EXPORTS)."""
    owner = {}
    for domain, name in EXPORTS.items():
        for c in _index(name)["column"]:
            owner.setdefault(c, domain)
    return owner


def available_columns():
    """Every column of the current exports, sorted."""
    return sorted(_owners())


def descriptions():
    """column -> the export's own description (from the export that owns the column; may be empty)."""
    owner = _owners()
    out = {}
    for domain, name in EXPORTS.items():
        idx = _index(name)
        for c, d in zip(idx["column"], idx["description"]):
            if owner[c] == domain:
                out[c] = str(d).strip()
    return out


def _read_export(domain, cols, as_str):
    path = _data_file(export_dir(domain))
    dtype = str if as_str else {"Study": str, "sid": str, "Visit": str}
    df = pd.read_csv(path, usecols=KEY + cols, low_memory=False, dtype=dtype)
    if as_str:
        for c in cols:
            df[c] = df[c].str.strip().mask(lambda s: s.isin(["", "nan", "NA"]))
    df["Study"] = df["Study"].str.strip()
    df["sid"] = df["sid"].str.strip()
    df["Visit"] = pd.to_numeric(df["Visit"], errors="raise")
    n0 = len(df)
    df = df.dropna(subset=KEY)
    n_nokey = n0 - len(df)
    df = df.drop_duplicates()
    n_copy = n0 - n_nokey - len(df)
    dup = df.duplicated(subset=KEY, keep=False)
    if dup.any():
        sys.exit(f"ERROR: {domain}: {int(dup.sum())} rows share a Study x sid x Visit with different values")
    print(f"  {domain}: {len(cols)} columns, {len(df)} rows "
          f"({n_nokey} without Study/sid/Visit, {n_copy} exact copies left out)")
    return df


def read_pheno(columns, as_str=False):
    """Study, sid, Visit (float) and `columns`, one row per Study x sid x Visit.

    as_str=True reads every column as text (stripped; "", "nan", "NA" -> missing):
    use it for ids, which numeric parsing would alter (leading zeros, long numbers).
    """
    columns = list(dict.fromkeys(c for c in columns if c not in KEY))
    owner = _owners()
    missing = [c for c in columns if c not in owner]
    if missing:
        sys.exit(f"ERROR: {len(missing)} columns in no current export: {missing[:20]}")

    print(f"read_pheno: {len(columns)} columns from {RAW_DIR}")
    out = None
    for domain in EXPORTS:
        cols = [c for c in columns if owner[c] == domain]
        if not cols:
            continue
        df = _read_export(domain, cols, as_str)
        out = df if out is None else out.merge(df, on=KEY, how="outer", validate="one_to_one")
    if out is None:
        sys.exit("ERROR: read_pheno called with no columns")
    if out.duplicated(subset=KEY).any():
        sys.exit("ERROR: read_pheno: repeated Study x sid x Visit after the merge")
    print(f"read_pheno: {len(out)} rows")
    return out[KEY + columns]
