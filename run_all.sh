#!/bin/bash
# Full reanalysis. Needs limma and edgeR; set R_LIBS_USER if they live in a
# local library.
set -euo pipefail
cd "$(dirname "$0")"
[ -f data/GSE325735_human_raw_counts.txt.gz ] || ./get_data.sh
python3 samples.py
Rscript reported_validation.R
Rscript age_range.R
Rscript screen_hits.R
Rscript lifespan.R
Rscript predictor_validation.R
echo "Done. Logs and tables are in out/."
