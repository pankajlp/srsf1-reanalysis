#!/bin/bash
# Data for the reanalysis of Plesa et al., Nature Aging 2026 (SRSF1).
# GEO: GSE325735 (RNA-seq, 839 samples, human + mouse) and GSE326022 (EPIC arrays).
# Only the RNA-seq count matrices are fetched here; the 505 MB EPIC tar is not
# needed for any check in FINDINGS.md.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p data
B=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE325nnn/GSE325735
for f in GSE325735_human_raw_counts.txt.gz GSE325735_mouse_raw_counts.txt.gz; do
  [ -f "data/$f" ] || curl -sSL --retry 3 -o "data/$f" "$B/suppl/$f"
done
# Fleischer et al. 2018 (GSE113957), the fibroblast cohort the paper's age
# predictor is trained on: 133 donors, ages 1-94. FPKM is all that is deposited.
[ -f data/GSE113957_fpkm.txt.gz ] || curl -sSL --retry 3 -o data/GSE113957_fpkm.txt.gz \
  https://ftp.ncbi.nlm.nih.gov/geo/series/GSE113nnn/GSE113957/suppl/GSE113957_fpkm.txt.gz
[ -f data/GSE113957_series.txt ] || curl -sSL --retry 3 \
  "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113957&targ=gsm&form=text&view=brief" \
  -o data/GSE113957_series.txt

# HGNC map, to join the Ensembl IDs in GSE325735 to the gene symbols in GSE113957
[ -f data/hgnc_complete_set.txt ] || curl -sSL --retry 3 -o data/hgnc_complete_set.txt \
  https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt

# series metadata (sample titles and characteristics)
for acc in GSE325735; do
  [ -f "data/${acc}_series.txt" ] || curl -sSL --retry 3 \
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=${acc}&targ=gsm&form=text&view=brief" \
    -o "data/${acc}_series.txt"
done
ls -l data
