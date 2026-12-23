"""
Step 1 - Build the sample table from the GEO series matrix.

Input : data/raw/GSE223817_series_matrix.txt.gz
Output: results/samples.csv  (one row per sample, one column per characteristic)

The series matrix stores sample information as rows that start with
"!Sample_...". Each row has one tab-separated value per sample. The
characteristics rows look like  "disease state: Endometriosis".
"""
import gzip
from pathlib import Path

import pandas as pd

RAW = Path("data/raw/GSE223817_series_matrix.txt.gz")
OUT = Path("results/samples.csv")

ids = None
titles = None
char_rows = []

with gzip.open(RAW, "rt") as f:
    for line in f:
        if line.startswith("!series_matrix_table_begin"):
            break  # everything we need is above the data table
        parts = [p.strip('"') for p in line.rstrip("\n").split("\t")]
        if parts[0] == "!Sample_geo_accession":
            ids = parts[1:]
        elif parts[0] == "!Sample_title":
            titles = parts[1:]
        elif parts[0] == "!Sample_characteristics_ch1":
            char_rows.append(parts[1:])

columns = {}
for row in char_rows:
    names = {v.split(": ", 1)[0] for v in row}
    # Every value in one row must share one field name; otherwise columns shifted.
    assert len(names) == 1, f"Mixed field names in one row: {names}"
    name = names.pop()
    columns[name] = [v.split(": ", 1)[1] for v in row]

samples = pd.DataFrame(columns, index=pd.Index(ids, name="gsm"))

# The M-value file labels its columns "Sample_1", "Sample_2", ... .
# The sample title ends with that same label, so keep it to link the two files.
samples["array_label"] = [t.split()[-1] for t in titles]
assert samples["array_label"].is_unique

# Tidy names. GEO spells the site field "recruiment" (sic).
samples = samples.rename(columns={
    "disease state": "disease",
    "cycle phase": "phase",
    "recruiment": "site",
    "sentrix.id": "sentrix_id",
})
samples["age"] = pd.to_numeric(samples["age"], errors="coerce")
# Outcome as 0/1: 1 = endometriosis, 0 = control
samples["y"] = (samples["disease"] == "Endometriosis").astype(int)

# Drop columns that are identical for every sample (they carry no information)
constant = [c for c in samples.columns if samples[c].nunique() == 1]
samples = samples.drop(columns=constant)

OUT.parent.mkdir(exist_ok=True)
samples.to_csv(OUT)

# ---- Sanity checks against numbers verified on the GEO page ----
print("Dropped constant columns:", constant)
print("Samples:", len(samples))
print(samples["disease"].value_counts(), "\n")
assert len(samples) == 984
assert (samples["y"] == 1).sum() == 637 and (samples["y"] == 0).sum() == 347

print(pd.crosstab(samples["site"], samples["disease"], margins=True), "\n")
print(pd.crosstab(samples["phase"], samples["disease"], margins=True), "\n")
print(pd.crosstab(samples["batch"], samples["disease"], margins=True), "\n")
print(pd.crosstab(samples["euro"], samples["disease"], margins=True), "\n")
print("Age summary by group:\n", samples.groupby("disease")["age"].describe())
print("Missing values per column:\n", samples.isna().sum())
