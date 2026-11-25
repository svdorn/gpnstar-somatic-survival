#!/bin/bash
# Reproduce the paper's survival results from AACR Project GENIE 19.0-public. Run from the repository folder:
#
#   bash paper/reproduce.sh GENIE_DIR OUT_DIR [GPN_STAR_DIR]
#
# GPN_STAR_DIR is a local download of the GPN-Star scores (see the README). Without it the scores are read
# remotely, which is slow for the ~460,000 GENIE SNVs.
set -euo pipefail
if [ $# -lt 2 ]; then echo "usage: bash paper/reproduce.sh GENIE_DIR OUT_DIR [GPN_STAR_DIR]"; exit 1; fi
GENIE=$1
OUT=$2
SCORES=${3:-}

Rscript paper/prepare_genie.R "$GENIE" "$OUT"
python score_mutations.py "$OUT/mutations.tsv" "$OUT/mutations_scored.tsv" --hg19 ${SCORES:+--scores "$SCORES"}
for set in coding missense splice; do
  Rscript run_carrier_cox.R "$OUT/mutations_scored.tsv" "$OUT/clinical.tsv" "$OUT/results_$set.tsv" \
    --set "$set" --covariates age,sex --strata center,variant_class --fdr-by cancer
done
Rscript paper/compare_results.R "$OUT"
