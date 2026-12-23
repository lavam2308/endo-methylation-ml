"""
Step 3 - Map the 8 panel genes to CpGs and compute one score per gene.

Genes were chosen from Ducreux et al. 2025 (Clin Epigenetics,
doi:10.1186/s13148-025-01828-w), eutopic endometrium vs control results,
BEFORE looking at GSE223817:
    HOXA10, HOXA11, PGR, PTGS2, TWIST1, RASSF1, H19, IL12B

Pre-specified CpG rule (frozen before any case-control comparison):
  - the gene appears in the manifest's UCSC_RefGene_Name, AND
  - for that same gene entry, UCSC_RefGene_Group is a promoter-type region:
    TSS1500, TSS200, 5'UTR or 1stExon, AND
  - Relation_to_UCSC_CpG_Island is Island, N_Shore or S_Shore, AND
  - the CpG passed probe filtering in step 2.
Gene score = mean M-value of that gene's selected CpGs (per sample).

Outputs: results/panel_cpgs.csv   which CpGs feed each gene score
         results/panel_scores.csv one column per gene, one row per sample
"""
from pathlib import Path

import numpy as np
import pandas as pd

RAW = Path("data/raw")
RES = Path("results")

PANEL = ["HOXA10", "HOXA11", "PGR", "PTGS2", "TWIST1", "RASSF1", "H19", "IL12B"]
PROMOTER = {"TSS1500", "TSS200", "5'UTR", "1stExon"}
ISLAND_SHORE = {"Island", "N_Shore", "S_Shore"}

man = pd.read_csv(RAW / "GPL21145_manifest.csv.gz", skiprows=7, dtype=str,
                  usecols=["IlmnID", "CHR", "MAPINFO", "UCSC_RefGene_Name",
                           "UCSC_RefGene_Group", "Relation_to_UCSC_CpG_Island"])
man = man.dropna(subset=["UCSC_RefGene_Name"])

rows = []
for r in man.itertuples(index=False):
    names = r.UCSC_RefGene_Name.split(";")
    groups = str(r.UCSC_RefGene_Group).split(";")
    # names[i] and groups[i] describe the same transcript
    for gene, group in zip(names, groups):
        if gene in PANEL:
            rows.append({"cpg": r.IlmnID, "gene": gene, "group": group,
                         "island": r.Relation_to_UCSC_CpG_Island,
                         "chr": r.CHR, "pos": int(r.MAPINFO)})
hits = pd.DataFrame(rows).drop_duplicates()

cpg_ids = pd.read_csv(RES / "cpg_ids.csv")["cpg"]
col_of = pd.Series(np.arange(len(cpg_ids)), index=cpg_ids)

hits["promoter"] = hits["group"].isin(PROMOTER)
hits["island_or_shore"] = hits["island"].isin(ISLAND_SHORE)
hits["passed_filter"] = hits["cpg"].isin(col_of.index)
selected = hits[hits.promoter & hits.island_or_shore & hits.passed_filter]
# One CpG can be listed for several transcripts of the same gene: keep it once
selected = selected.drop_duplicates(subset=["cpg", "gene"]).sort_values(["gene", "pos"])
selected.to_csv(RES / "panel_cpgs.csv", index=False)

summary = hits.groupby("gene").agg(
    any_probe=("cpg", "nunique"),
    promoter_island_shore=("cpg", lambda s: s[hits.loc[s.index, "promoter"]
                                              & hits.loc[s.index, "island_or_shore"]].nunique()),
)
summary["selected_after_filter"] = selected.groupby("gene")["cpg"].nunique()
print(summary.reindex(PANEL).fillna(0).astype(int).to_string())

X = np.load(RES / "mvalues.npy", mmap_mode="r")
samples = pd.read_csv(RES / "samples.csv", index_col="gsm")
scores = pd.DataFrame(index=samples.index)
for gene in PANEL:
    cols = col_of[selected.loc[selected.gene == gene, "cpg"]].to_numpy()
    if len(cols) == 0:
        print(f"WARNING: no CpGs selected for {gene}")
        continue
    scores[gene] = np.asarray(X[:, cols]).mean(axis=1)
scores.to_csv(RES / "panel_scores.csv")
print("\nPanel score matrix:", scores.shape)
