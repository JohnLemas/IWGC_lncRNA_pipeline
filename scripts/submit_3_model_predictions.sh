#!/bin/bash
# Phase 3 - coding-potential / lncRNA prediction models.
#
# MODEL_MODE=funnel (default): each stage only sees the survivors of the one before it.
#   stage 1   10  FEELnc filter                  all StringTie candidates  -> $FEELNC_GTF + $FEELNC_FASTA
#   stage 2   11  CPAT-plant                     FEELnc survivors   \
#             12  PlantLncBoost                  FEELnc survivors    > run in parallel
#             14  DIAMOND blastx vs UniProt      FEELnc survivors   /
#   stage 3   13  LncFinder: first gates FEELnc AND CPAT AND lncBoost AND no DIAMOND hit, then runs on those only
#   Step 16 (submit_4) then takes the transcripts that pass LncFinder as the final set.
#
# MODEL_MODE=all (benchmarking): 10-14 all run on ALL StringTie candidates and step 16 intersects them,
#   with the per-tool pass/fail table. Outputs go to *_all directories, so it never overwrites funnel results.
#       MODEL_MODE=all bash submit_3_model_predictions.sh
#   Use the same MODEL_MODE for submit_4_final_outputs.sh.
#
# Usage: bash submit_3_model_predictions.sh [--dry-run]
#   --dry-run  show what would be submitted without submitting
#
# No job-ID dependencies: each run submits only the steps whose inputs are ready and whose outputs are not done.
# Run it again after each stage finishes (funnel: three runs - FEELnc; CPAT/lncBoost/DIAMOND; LncFinder).

set -eo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/submit_lib.sh"
parse_flags "$@"
echo "Workflow mode: ${MODEL_MODE}"

need_file "$REF_ANN"             "mRNA GTF (config: REF_ANN)"
need_file "$FEELNC_SIF"          "FEELnc image"
need_dir  "$FEELNC_HOME"         "FEELnc install (config: FEELNC_HOME)"
need_file "$SEQKIT_SIF"          "seqkit image (FEELnc survivors FASTA, LncFinder input)"
need_file "$IWGC_LNC_SIF"        "R tools image (LncFinder gate / intersect)"
need_file "$CPAT_SIF"            "CPAT image"
need_file "$CPAT_HEXAMER"        "CPAT hexamer table"
need_file "$CPAT_LOGIT"          "CPAT logit model"
need_file "$LNCBOOST_SIF"        "PlantLncBoost image"
need_dir  "$LNCBOOST_SCRIPT_DIR" "PlantLncBoost scripts"
need_file "$LNCBOOST_MODEL"      "PlantLncBoost model"
need_file "$LNCFINDER_SIF"       "LncFinder image"
need_file "$DIAMOND_DB"          "DIAMOND UniProt db"
preflight_done

# FEELnc needs the tissue-tracking summary (step 15) to split candidates by library strandedness
step_single feelnc    10_FEELnc_filter.sb  feelnc    --done "$FEELNC_GTF" "$FEELNC_FASTA" \
    --need "$CANDIDATES_GTF" "$CANDIDATES_FASTA" "$REF_ANN" "$TRACKING_SUMMARY" "$METADATA"

# 11, 12 and 14 read $MODEL_FASTA (funnel: the FEELnc survivors; all: every StringTie candidate)
step_single cpat      11_cpat.sb           cpat      --done "$CPAT_OUT"        --need "$MODEL_FASTA"
step_single lncboost  12_lncBoost.sb       lncboost  --done "$LNCBOOST_PREDS"  --need "$MODEL_FASTA"
step_single diamond   14_DIAMOND.sb        diamond   --done "$DIAMOND_OUT"     --need "$MODEL_FASTA" "$DIAMOND_DB"

# 13 LncFinder. Funnel: it first builds its own input (FEELnc AND CPAT AND lncBoost AND no DIAMOND hit),
# so it waits for all four. All: it reads every StringTie candidate.
if [ "$MODEL_MODE" = "funnel" ]; then
    step_single lncfinder 13_lncFinder.sb lncfinder --done "$LNCFINDER_CSV" \
        --need "$FEELNC_GTF" "$CPAT_OUT" "$LNCBOOST_PREDS" "$DIAMOND_OUT" "$CANDIDATES_FASTA"
else
    step_single lncfinder 13_lncFinder.sb lncfinder --done "$LNCFINDER_CSV" --need "$LNCFINDER_FASTA"
fi

print_status