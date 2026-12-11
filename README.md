# MESSI manuscript: analysis and figure code

This repository turns the outputs of the [MESSI Nextflow pipeline](https://github.com/CompBio-Lab/MESSI-pipeline) into the derived tables and figures of the MESSI manuscript.

The code has two layers:

1. **Processing.** `src/processing/` reads `data/raw/` and writes derived tables to `data/processed/`.
2. **Figures.** Each figure has its own script. It reads only `data/processed/` (and `assets/`), sources only `src/common/`, and writes one PDF to `results/figures/`.

## Requirements

- R 4.3.3, with these packages:
  - ggplot2 4.0.0, patchwork 1.3.0, cowplot
  - dplyr, tidyr, readr, stringr, tibble, purrr, data.table
  - here, ggrepel, ggh4x, ggtext, scales, png, survival, viridisLite
  - msigdbr, AnnotationDbi, org.Hs.eg.db, illuminaHumanv4.db


## Data

Input data are on Zenodo: [10.5281/zenodo.23965904](https://doi.org/10.5281/zenodo.23965904). Unpack them so that `data/raw/` has this layout:

```
data/raw/
  final_classification_results/{bulk,multimodal,covid_only,htx_only,pca50-all-data}/copied_results_*/   original pipeline runs
  final_survival_results/copied_results_*/                                                          survival run
  real_data_all_sklearn_only.tar.gz, real_data_all_sklearn_only_pca.tar.gz                           scikit-learn re-runs (real data, PCA50)
  new_sim_results/{new_sim_no_sklearn,new_sim_sklearn_only}/                                         simulation: 144 datasets x 3 replicates
  known_gene_sets/                                                                                   known disease genes
```

The repository tracks these small inputs in `assets/`:

| File | Purpose |
|---|---|
| `fig1_overview.png` | Fig 1. Artwork; no script. |
| `fig2_pipeline_map.pdf` | Fig 2. Artwork; no script. |
| `sc_design_concept.png` | Fig 5A. Artwork. |

## Run

From the repository root:

```bash
bash scripts/run_all.sh            # processing + all figures (about 7 minutes; = make all)
bash scripts/run_all.sh figures    # figures only, from existing data/processed (about 1 minute; = make figures)
```

- Figures go to `results/figures/main/` and `results/figures/supp/`, as PDF plus a 4200-px-wide PNG. The PNGs are rendered from the PDFs by `scripts/pdf_to_png.py`.

## Figures

| Figure | Output | Script | Main inputs (`data/processed/` unless noted) |
|---|---|---|---|
| Fig 1 | `main/Fig1.png` | none (artwork) | `assets/fig1_overview.png` |
| Fig 2 | `main/Fig2.pdf` | none (artwork) | `assets/fig2_pipeline_map.pdf` |
| Fig 3 | `main/Fig3.pdf` | `src/fig3_bulk_benchmark/fig3.R` | `real_prediction/benchmark_stats_plot_data.rds`, `real_prediction/tables/integration_gain_tests.csv`, `computational_cost/cost_tree_only.rds` |
| Fig 4 | `main/Fig4.pdf` | `src/fig4_known_genes/fig4.R` | `biology/tables/{known_gene_discrimination_and_null_12methods,cancer_feature_permutation_summary}.csv`, `biology/ranked_genes.rds`, `real_prediction/tables/pooled_metrics_all.csv`, `single_cell/sc_known_gene_discrimination.csv` |
| Fig 5 | `main/Fig5.pdf` | `src/fig5_single_cell/fig5.R` | `single_cell/{sc_pooled_metrics,sc_integration_gain,sc_ranks_per_dataset,sc_vs_bulk_rank,...}.csv`, `assets/sc_design_concept.png` |
| Fig 6 | `main/Fig6.pdf` | `src/fig6_simulation/fig6.R` | `simulation_multiseed/tables/overview_rho_average.csv` |
| Fig 7 | `main/Fig7.pdf` | `src/fig7_survival/fig7.R` | `survival/survival_plot_data.rds` |
| S1 | `supp/S1.pdf` | `src/supp/s1.R` | `real_prediction/benchmark_stats_plot_data.rds`, `benchmark_stats/benchmark_stats_plot_data.rds` (row order) |
| S2 | `supp/S2.pdf` | `src/supp/s2.R` | `real_prediction/` and `benchmark_stats/` `benchmark_stats_plot_data.rds`; writes `results/tables/s2/` |
| S3 (2 parts) | `supp/S3_1.pdf`, `supp/S3_2.pdf` | `src/supp/s3.R` | `pca50_comparison/tables/{bulk_paired_metrics,bulk_auroc_summary}.csv`, `real_prediction/tables/integration_gain.csv`; writes `results/tables/s3/` |
| S4 | `supp/S4.pdf` | `src/supp/s4.R` | `cost/cost_plot_data.rds`, `computational_cost/{cost_plot_data,cost_tree_only}.rds`; writes `results/tables/s4/` |
| S5 | `supp/S5.pdf` | `src/supp/s5.R` | `biology/tables/known_gene_discrimination_and_null_12methods.csv` |
| S6 | `supp/S6.pdf` | `src/supp/s6.R` | `single_cell/{sc_perf_detail_table,sc_fold_metrics_all_variants}.csv` |
| S7 (2 parts) | `supp/S7_1.pdf`, `supp/S7_2.pdf` | `src/supp/s7.R` | `simulation_multiseed/tables/mean_sd_by_fixed_setting.csv` |
| S8 | `supp/S8.pdf` | `src/supp/s8.R` | `survival/survival_plot_data.rds` |
| S9 | `supp/S9.pdf` | `src/supp/s9.R` | `real_prediction/benchmark_stats_plot_data.rds` (calibration) |
| S10 | `supp/S10.pdf` | `src/supp/s10.R` | `cohort_sensitivity/{mean_ranks_all_five_sets,dataset_membership}.csv` |
| S11 | `supp/S11.pdf` | `src/supp/s11.R` | `simulation_multiseed/tables/mean_sd_by_fixed_setting.csv` |


## Directories

- `src/common/`: shared helpers (house theme, method labels, statistics utilities, `save_figure()`).
- `src/processing/`: processing steps.
- `src/fig*/`, `src/supp/`: one script per figure.
- `scripts/`: `run_all.sh`, `pdf_to_png.py`; `Makefile` wraps `run_all.sh`.
- `assets/`: artwork and small tracked inputs.
- `data/`, `results/`, `logs/`: not tracked
