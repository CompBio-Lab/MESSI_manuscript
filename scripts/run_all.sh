#!/usr/bin/env bash
# Raw pipeline outputs (data/raw) -> derived tables (data/processed) -> figures (results/figures).
# Raw locations are defined once in src/common/paths.R and src/common/paths.py (layout: README.md).
# Run from anywhere: bash scripts/run_all.sh            (about 13 minutes on a laptop)
# Steps can be skipped with: bash scripts/run_all.sh figures   (figures only, from existing tables)
# Needs R 4.3.3 and Python >= 3.11 (pandas, numpy, scikit-learn, PyMuPDF). Optional environment:
#   RSCRIPT, PYTHON                 interpreters (default: Rscript and python on PATH)
# Logs: logs/<step>_<script>.log. Stops at the first failing step and prints the end of its log.
set -euo pipefail
cd "$(dirname "$0")/.."
[ -f MESSI_figures.Rproj ] || { echo "run from the repository (MESSI_figures.Rproj not found)" >&2; exit 1; }
RSCRIPT="${RSCRIPT:-Rscript}"
PYTHON="${PYTHON:-python}"
export RSCRIPT
mkdir -p logs
STEP=0
run() {  # run <script>; R or Python chosen by extension
  local f="$1" t0 log; t0=$(date +%s); STEP=$((STEP + 1))
  log="logs/$(printf %02d "$STEP")_$(basename "$f").log"
  case "$f" in
    *.R)  cmd=("$RSCRIPT" "$f") ;;
    *.py) cmd=("$PYTHON" -I "$f") ;;
    *.sh) cmd=(bash "$f") ;;
  esac
  if "${cmd[@]}" > "$log" 2>&1; then
    echo "ok   $(( $(date +%s) - t0 ))s  $f"
  else
    echo "FAIL $f  (log: $log)"; tail -25 "$log"; exit 1
  fi
}
P=src/processing

if [ "${1:-all}" != "figures" ]; then
  # Submitted bulk + multimodal benchmark (October runs: data/raw/real/oct2026/{bulk,multimodal})
  run $P/benchmark/submitted_benchmark_stats.R
  run $P/benchmark/submitted_integration_gain.R
  run $P/cost/process_cost.R
  # Real data with the December scikit-learn re-run (data/raw/real/dec2026/sklearn_only + real/oct2026):
  # delivery audit, merged predictions, statistics
  run $P/audit/real_audit.py
  run $P/benchmark/prepare_real_predictions.py
  run $P/benchmark/real_prediction_stats.R
  # Cost from the Nextflow execution trace of the December re-run (real_data_all_sklearn_only.tar.gz)
  run $P/cost/extract_trace_records.R
  run $P/cost/sklearn_trace_cost.py
  run $P/cost/cost_tables.R
  # Simulation (data/raw/simulation/dec2026/{no_sklearn,sklearn_only}: 144 datasets = 48 settings x 3 replicates);
  # raw_data_receipt inventories all of data/raw and writes the PCA50 predictions (real_data_all_sklearn_only_pca.tar.gz)
  run $P/simulation/metrics_non_sklearn.py
  run $P/simulation/audit_sklearn_delivery.py
  run $P/simulation/raw_data_receipt.py
  run $P/simulation/metrics_all.py
  run $P/simulation/mean_sd_by_setting.R
  # Raw versus PCA50, cohort sensitivity
  run $P/pca50/pca50_comparison.R
  run $P/cohort/audit_prediction_ids.py
  run $P/cohort/cohort_sensitivity.R
  # Single cell (merged predictions from the real-data steps above)
  run $P/single_cell/single_cell_metrics.R
  # Known genes (data/raw/reference_known_gene_sets; feature tables of real/oct2026 and the December archive;
  # feature-permutation null of all methods, B = 10000: about 10 minutes)
  run $P/biology/known_genes_bulk.R
  run $P/biology/known_genes_single_cell.R
  run $P/biology/stage_feature_weights.py
  run $P/biology/known_gene_null.R
  run $P/biology/biology_report.R
  # Survival (data/raw/survival/oct2026_momix)
  run $P/survival/survival_metrics.R
fi

# Figures: one script per figure (Fig 1 and Fig 2 are artwork in assets/)
for f in src/fig3_bulk_benchmark/fig3.R src/fig4_known_genes/fig4.R src/fig5_single_cell/fig5.R \
         src/fig6_simulation/fig6.R src/fig7_survival/fig7.R \
         src/supp/s1.R src/supp/s2.R src/supp/s3.R src/supp/s4.R src/supp/s5.R src/supp/s6.R \
         src/supp/s7.R src/supp/s8.R src/supp/s9.R src/supp/s10.R src/supp/s11.R; do
  run "$f"
done
mkdir -p results/figures/main
cp assets/fig1_overview.png results/figures/main/Fig1.png
cp assets/fig2_pipeline_map.pdf results/figures/main/Fig2.pdf
run scripts/pdf_to_png.py
echo "done: results/figures/{main,supp}"
