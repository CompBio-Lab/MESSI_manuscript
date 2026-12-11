# ==============================================================================
# single_cell_metrics.R - single-cell (pseudobulk) benchmark metrics for Fig 5 and Fig S6.
# Three datasets: covid_multiomics, covid_organ (no MOGONET) and htx_cell_views (with MOGONET),
# plus the single-view Logistic runs on each view. Fold and pooled metrics use the same functions
# as the bulk benchmark (compute_fold_metrics, compute_pooled_metrics). Default hyperparameters.
#
#
# Inputs:  data/processed/real_prediction/inputs/merged_predictions.csv
#          data/processed/real_prediction/tables/mean_ranks_roc_auc_dataset_level.csv (bulk mean ranks)
# Outputs (data/processed/single_cell/):
#
#   sc_fold_metrics_all_variants.csv  per method variant x dataset/view x fold (Fig S6)
#   sc_perf_detail_table.csv          mean over the 5 folds, every variant + single-view Logistic (Fig S6)
#   sc_pooled_metrics.csv             pooled out-of-fold metrics + per-fold ROC-AUC range (Fig 5B, text)
#   sc_integration_gain.csv           ROC-AUC gain over single-view Logistic (Fig 5C)
#   sc_ranks_per_dataset.csv          rank per dataset, 1 = best pooled ROC-AUC (Fig 5D)
#   sc_vs_bulk_rank.csv               single-cell vs bulk mean rank + Spearman rho (Fig 5E)
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr); library(here)
})
source(here::here("src/common/benchmark_stats_utils.R"))
OUT <- here::here("data/processed/single_cell"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

SC_DATASETS <- c("covid_multiomics", "covid_organ", "htx_cell_views")
SC_LABELS   <- c(covid_multiomics = "COVID multiomics", covid_organ = "COVID organ",
                 htx_cell_views   = "Heart transplant")
# representative variants = same as the bulk main text (DIABLO-N, RGCCA-F, 2 components)
KEEP <- c("diablo-null_ncomp-2", "rgcca-full_ncomp-2", "caret_multimodal",
          "cooperative_learning", "integrao", "mofa", "mogonet",
          "sklearn-Logit-empty", "sklearn-MLP-empty",
          "sklearn-Random_Forest-empty", "sklearn-XGBoost-empty")
METRIC_LAB <- c(roc_auc = "ROC-AUC", pr_auc = "PR-AUC")

# ---- predictions, fold metrics ----------------------------------------------------
pred_all <- read_csv(here::here("data/processed/real_prediction/inputs/merged_predictions.csv"), show_col_types = FALSE) %>%
  filter(str_detect(dataset, "^(covid_multiomics|covid_organ|htx_cell_views)(-|$)"))
fold_all <- compute_fold_metrics(pred_all) %>%
  mutate(base_ds = str_extract(dataset, paste0("^(", paste(SC_DATASETS, collapse = "|"), ")")),
         view = ifelse(dataset == base_ds, NA_character_, str_remove(dataset, paste0("^", base_ds, "-"))))
write_csv(fold_all, file.path(OUT, "sc_fold_metrics_all_variants.csv"))

fold <- fold_all %>% filter(dataset %in% SC_DATASETS, method_name %in% KEEP) %>%
  mutate(label = bench_label(method_name, collapse = TRUE),
         ds = factor(SC_LABELS[dataset], levels = SC_LABELS))

# ---- pooled out-of-fold metrics per method x dataset (+ min-max of the 5 per-fold ROC-AUCs) ----
pooled <- compute_pooled_metrics(pred_all %>% filter(dataset %in% SC_DATASETS, method_name %in% KEEP)) %>%
  mutate(label = bench_label(method_name), class = method_class(method_name))
rng <- fold %>% group_by(method_name, dataset) %>%
  summarise(fold_min = min(roc_auc, na.rm = TRUE), fold_max = max(roc_auc, na.rm = TRUE),
            fold_mean = mean(roc_auc, na.rm = TRUE), .groups = "drop")
pooled <- pooled %>% left_join(rng, by = c("method_name", "dataset"))
write_csv(pooled %>% select(label, class, dataset, n, n_pos, pooled_roc_auc = roc_auc, pooled_pr_auc = pr_auc,
                            fold_mean, fold_min, fold_max, everything()),
          file.path(OUT, "sc_pooled_metrics.csv"))

# ---- every variant + single-view Logistic, mean over folds (Fig S6) ------------------
multi <- fold_all %>% filter(dataset %in% SC_DATASETS) %>%
  mutate(row = bench_label(method_name, collapse = FALSE))
single <- fold_all %>% filter(!is.na(view), method_name == "sklearn-Logit-empty") %>%
  group_by(base_ds, view) %>% summarise(roc_auc = mean(roc_auc), pr_auc = mean(pr_auc), .groups = "drop") %>%
  group_by(base_ds) %>%
  summarise(`Logistic, best single view (post hoc)` = list(c(max(roc_auc), max(pr_auc))),
            `Logistic, median single view` = list(c(median(roc_auc), median(pr_auc))), .groups = "drop") %>%
  pivot_longer(-base_ds, names_to = "row") %>%
  mutate(roc_auc = sapply(value, `[`, 1), pr_auc = sapply(value, `[`, 2)) %>% select(-value) %>%
  rename(dataset = base_ds)
det <- bind_rows(
  multi %>% group_by(row, dataset) %>% summarise(roc_auc = mean(roc_auc), pr_auc = mean(pr_auc), .groups = "drop"),
  single) %>%
  pivot_longer(c(roc_auc, pr_auc), names_to = "metric") %>%
  mutate(metric = factor(METRIC_LAB[metric], levels = METRIC_LAB),
         ds = factor(SC_LABELS[dataset], levels = SC_LABELS))
write_csv(det, file.path(OUT, "sc_perf_detail_table.csv"))

# ---- integration gain vs single-view Logistic (same definition as the bulk integration gain) ----
sv <- compute_pooled_metrics(pred_all %>% filter(method_name == "sklearn-Logit-empty", !dataset %in% SC_DATASETS)) %>%
  mutate(parent = str_extract(dataset, paste0("^(", paste(SC_DATASETS, collapse = "|"), ")")),
         view = str_remove(dataset, paste0("^", parent, "-"))) %>% filter(!is.na(parent))
sv_ref <- sv %>% group_by(dataset = parent) %>%
  summarise(n_views = n(), roc_best = max(roc_auc), roc_mean = mean(roc_auc),
            best_view = view[which.max(roc_auc)], .groups = "drop")
gain <- pooled %>% select(label, class, method_name, dataset, roc_auc) %>%
  left_join(sv_ref, by = "dataset") %>%
  mutate(gain_mean = roc_auc - roc_mean, gain_best = roc_auc - roc_best)
write_csv(gain, file.path(OUT, "sc_integration_gain.csv"))

# ---- ranks per dataset (1 = best pooled ROC-AUC) and comparison with the bulk mean rank ----
rk <- pooled %>% group_by(dataset) %>% mutate(rank = rank(-roc_auc, ties.method = "average")) %>% ungroup()
sc_rank <- rk %>% group_by(label, class) %>% summarise(sc_rank = mean(rank), n_ds = n(), .groups = "drop")
bulk_rank <- read_csv(here::here("data/processed/real_prediction/tables/mean_ranks_roc_auc_dataset_level.csv"),
                      show_col_types = FALSE) %>% rename(label = method_name, bulk_rank = mean_rank)
rk_cmp <- sc_rank %>% inner_join(bulk_rank, by = "label")
stopifnot(nrow(rk_cmp) == nrow(sc_rank))
rho <- cor(rk_cmp$sc_rank, rk_cmp$bulk_rank, method = "spearman")
rho_noMOG <- with(filter(rk_cmp, label != "MOGONET"), cor(sc_rank, bulk_rank, method = "spearman"))
write_csv(rk %>% select(label, class, dataset, roc_auc, rank), file.path(OUT, "sc_ranks_per_dataset.csv"))
write_csv(rk_cmp %>% mutate(spearman_rho = rho, spearman_rho_without_MOGONET = rho_noMOG),
          file.path(OUT, "sc_vs_bulk_rank.csv"))
message(sprintf("Spearman rho single-cell vs bulk mean rank: %.2f (without MOGONET %.2f)", rho, rho_noMOG))
message("[done] single-cell tables -> ", OUT)
