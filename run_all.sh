#!/usr/bin/env bash
# Re-run the whole analysis from the committed data, in order, stopping at the
# first failure. Clears results/ and figures/ first, so nothing stale survives.
#
#   bash run_all.sh            everything (about 30 minutes; step 4 takes most of it)
#   bash run_all.sh --plots    redraw the figures from the existing results
#
# Needs: pip install -r requirements.txt, and R with edgeR, limma and statmod.
# Set PYTHON or RSCRIPT to use a particular interpreter.
set -euo pipefail
cd "$(dirname "$0")/scripts"
PY=${PYTHON:-python3}
RS=${RSCRIPT:-Rscript}
DATA=../data
RES=../results
RESPONSE=$DATA/GSE256271_normalized_expression.csv.gz
COUNTS=$DATA/GSE311770_rsem_gene_counts.tsv.gz
SHEET=$DATA/GSE311770_sample_sheet.csv
SYMBOLS=$DATA/annotation/ensembl_to_symbol.csv.gz
SETS=$DATA/genesets
DE=$RES/03_differential_expression/DE_lesional_vs_non_lesional_paired_symbols.csv.gz

step() { printf '\n########## %s ##########\n' "$1"; }

if [ "${1:-}" != "--plots" ]; then
  $PY -c "import numpy, pandas, scipy, statsmodels, gseapy, matplotlib"
  $RS -e 'suppressPackageStartupMessages({library(edgeR); library(statmod)})'
  rm -rf "$RES"
  mkdir -p "$RES"

  step "01 candidate gene audit"
  $PY 01_candidate_gene_audit.py --table $RESPONSE --gmt-dir $SETS --out $RES/01_candidate_audit
  step "02 sample sheet"
  $PY 02_build_sample_sheet.py --counts $COUNTS --geo-meta $DATA/GSE311770_geo_sample_metadata.csv --out $SHEET
  step "03 differential expression"
  $RS 03_differential_expression.R $COUNTS $SHEET $RES/03_differential_expression $SYMBOLS
  step "04 filter sensitivity (about 18 minutes)"
  $RS 04_filter_sensitivity.R $COUNTS $SHEET $RES/04_filter_sensitivity
  step "05 signature transfer"
  $PY 05_signature_transfer.py --target $RESPONSE --disease-de $DE --gmt-dir $SETS --out $RES/05_signature_transfer
  step "06 pathway annotation, response cohort"
  $PY 06_pathway_annotation_response.py --table $RESPONSE --gmt-dir $SETS --out $RES/06_pathway_response
  step "07 pathway annotation, lesional cohort"
  $PY 07_pathway_annotation_disease.py --table $DE --gmt-dir $SETS \
      --compare $RES/06_pathway_response/GSEA_ranked_list.csv.gz --out $RES/07_pathway_disease
  step "08 marker panels per patient"
  $PY 08_marker_panels.py --counts $COUNTS --sample-sheet $SHEET --annotation $SYMBOLS --out $RES/08_marker_panels
  step "09 confound checks"
  $PY 09_confound_checks.py --panel-scores $RES/08_marker_panels/panel_scores_per_sample.csv \
      --signature-genes $RES/05_signature_transfer/signature_genes.csv --target $RESPONSE \
      --out $RES/09_confound_checks
fi

step "figures"
rm -rf ../figures
mkdir -p ../figures
for f in plots/plot_0*.py; do
  $PY "$f" --results $RES --data $DATA --out ../figures
done
printf '\nAll steps finished.\n'
