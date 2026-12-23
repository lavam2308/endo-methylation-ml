#!/usr/bin/env bash
# Downloads every public input file into data/raw/.
# Run from the project folder:  bash scripts/00_download.sh
set -euo pipefail
mkdir -p data/raw/pidsley
cd data/raw

GEO=https://ftp.ncbi.nlm.nih.gov/geo
# 1. Sample metadata (GEO series matrix, ~47 KB)
curl -L -o GSE223817_series_matrix.txt.gz \
  $GEO/series/GSE223nnn/GSE223817/matrix/GSE223817_series_matrix.txt.gz
# 2. Normalised M-values from the authors (~3 GB)
curl -L -o GSE223817_Endo_Normalised_M_Values.txt.gz \
  $GEO/series/GSE223nnn/GSE223817/suppl/GSE223817_Endo_Normalised_M_Values.txt.gz
# 3. Illumina EPIC v1.0 manifest (probe -> gene annotation, ~161 MB)
curl -L -o GPL21145_manifest.csv.gz \
  $GEO/platforms/GPL21nnn/GPL21145/suppl/GPL21145_MethylationEPIC_15073387_v-1-0.csv.gz

# 4. Pidsley et al. 2016 (Genome Biology, doi:10.1186/s13059-016-1066-1)
#    supplementary probe lists, via the sirselim/illumina450k_filtering mirror
RAW=https://raw.githubusercontent.com/sirselim/illumina450k_filtering/master/EPIC
for n in 1 4 5 6; do
  curl -L -o pidsley/MOESM${n}.csv $RAW/13059_2016_1066_MOESM${n}_ESM.csv
done
echo "All downloads finished."
