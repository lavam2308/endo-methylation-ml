"""
Step 2 - Remove unreliable probes and save the M-values as a compact matrix.

Inputs : data/raw/GSE223817_Endo_Normalised_M_Values.txt.gz  (authors' normalised M-values)
         data/raw/GPL21145_manifest.csv.gz                    (Illumina EPIC v1.0 manifest)
         data/raw/pidsley/MOESM{1,4,5,6}.csv                  (Pidsley et al. 2016 probe lists)
         results/samples.csv                                  (from step 1)
Outputs: results/mvalues.npy        float32 matrix, rows = samples, columns = CpGs
         results/cpg_ids.csv        CpG ID for each column of mvalues.npy
         results/probe_filter_log.csv  how many probes each rule removed

Probe-removal rules (fixed before looking at any outcome association):
  1. Cross-reactive probes          - Pidsley 2016, Additional file 1
  2. Variant at the CpG site        - Pidsley 2016, Additional file 4 (all)
  3. Variant at the single-base extension site - Additional file 5 (all)
  4. Variant in the probe body with allele frequency >= 5% - Additional file 6
  5. Probes on chrX / chrY (all samples are female; X-inactivation adds
     sex-chromosome-specific methylation that is not disease signal)
  6. Probes missing from the manifest, or with any missing value
"""
import gzip
from pathlib import Path

import numpy as np
import pandas as pd

RAW = Path("data/raw")
RES = Path("results")

# ---------- build the exclusion list ----------
cross = set(pd.read_csv(RAW / "pidsley/MOESM1.csv").iloc[:, 0])
snp_cpg = set(pd.read_csv(RAW / "pidsley/MOESM4.csv")["PROBE"])
snp_sbe = set(pd.read_csv(RAW / "pidsley/MOESM5.csv")["PROBE"])
body = pd.read_csv(RAW / "pidsley/MOESM6.csv", dtype={"AF": str})
# Multi-allelic sites list one frequency per allele, e.g. "0.02;0.41": use the largest
body["AF_max"] = body["AF"].str.split(";").apply(lambda v: max(float(x) for x in v))
snp_body = set(body.loc[body["AF_max"] >= 0.05, "PROBE"])

# Illumina manifest: 7 header lines, then the [Assay] table, then a [Controls] section
manifest = pd.read_csv(RAW / "GPL21145_manifest.csv.gz", skiprows=7,
                       usecols=["IlmnID", "CHR"], dtype=str)
manifest = manifest[manifest["IlmnID"].str.startswith(("cg", "ch", "rs"), na=False)]
sex_chrom = set(manifest.loc[manifest["CHR"].isin(["X", "Y"]), "IlmnID"])
in_manifest = set(manifest["IlmnID"])

exclude = cross | snp_cpg | snp_sbe | snp_body | sex_chrom

# ---------- stream the big file, keeping only good probes ----------
samples = pd.read_csv(RES / "samples.csv", index_col="gsm")
order = samples["array_label"].tolist()  # put columns in sample-table order

kept_blocks, kept_ids = [], []
n_total = n_not_manifest = n_excluded = n_missing = 0
reader = pd.read_csv(RAW / "GSE223817_Endo_Normalised_M_Values.txt.gz",
                     sep="\t", index_col=0, chunksize=50_000)
for chunk in reader:
    n_total += len(chunk)
    ok_manifest = chunk.index.isin(list(in_manifest))
    n_not_manifest += (~ok_manifest).sum()
    chunk = chunk[ok_manifest]
    bad = chunk.index.isin(list(exclude))
    n_excluded += bad.sum()
    chunk = chunk[~bad]
    has_na = chunk.isna().any(axis=1).to_numpy()
    n_missing += has_na.sum()
    chunk = chunk[~has_na]
    kept_blocks.append(chunk[order].to_numpy(dtype=np.float32))
    kept_ids.extend(chunk.index)
    print(f"read {n_total:,} probes, kept {len(kept_ids):,}", flush=True)

X = np.vstack(kept_blocks).T  # transpose: rows = samples, columns = CpGs
np.save(RES / "mvalues.npy", X)
pd.Series(kept_ids, name="cpg").to_csv(RES / "cpg_ids.csv", index=False)

log = pd.DataFrame({
    "step": ["probes in file", "not in manifest", "Pidsley/sex-chromosome exclusion",
             "any missing value", "kept"],
    "n": [n_total, n_not_manifest, n_excluded, n_missing, len(kept_ids)],
})
log.to_csv(RES / "probe_filter_log.csv", index=False)
print(log.to_string(index=False))
print("Exclusion list sizes: cross-reactive", len(cross), "| CpG-site SNP", len(snp_cpg),
      "| SBE SNP", len(snp_sbe), "| probe-body SNP (AF>=5%)", len(snp_body),
      "| chrX/Y", len(sex_chrom))
print("Matrix shape (samples x CpGs):", X.shape)
