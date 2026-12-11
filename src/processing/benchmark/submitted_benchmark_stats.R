# ==============================================================================
# Benchmark statistics of the submitted bulk runs (sample-level out-of-fold predictions of the
# October bulk and multimodal pipeline runs in data/raw/real/oct2026/{bulk,multimodal}; messi_runs()).
#   - fold-level and pooled metrics for the 26 multimodal datasets, cross-checked against the
#     pipeline metrics.csv
#   - representative variant per method family (DIABLO, RGCCA) -> 11 methods
#   - Friedman + Nemenyi at dataset level (26 blocks) and fold level (130 blocks)
#   - calibration (reliability bins, Brier score, ECE)
#   - dataset landscape (subjects, positive proportion, cohort)
#
#
# Outputs: data/processed/benchmark_stats/tables/*.csv and
#          data/processed/benchmark_stats/benchmark_stats_plot_data.rds
#
# Usage: Rscript src/processing/benchmark/submitted_benchmark_stats.R
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr)
  library(tibble); library(here)
})
source(here::here("src/common/benchmark_stats_utils.R"))

outdir  <- here::here("data/processed/benchmark_stats")
tbl_dir <- file.path(outdir, "tables")
dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)

label_of <- function(m) bench_label(m, collapse = TRUE)
is_sklearn <- function(m) str_detect(m, "^sklearn")

# ------------------------------------------------------------------ load + filter
pred_all <- read_runs("all_langs-result.csv") %>% distinct(sample_name, y, phat, method_name, dataset, fold)
met_all  <- read_runs("metrics.csv") %>% distinct(method_name, dataset, .keep_all = TRUE)
message(sprintf("[runs] loaded %d run(s): %s", length(messi_runs()),
                paste(basename(messi_runs()), collapse = ", ")))

# Multimodal datasets = those with >= 1 non-sklearn (integration) method.
mm_datasets <- pred_all %>% group_by(dataset) %>%
  summarise(n_int = sum(!is_sklearn(unique(method_name))), .groups = "drop") %>%
  filter(n_int > 0) %>% pull(dataset)
stopifnot("expected 26 multimodal datasets" = length(mm_datasets) == 26)
pred <- pred_all %>% filter(dataset %in% mm_datasets)
met  <- met_all  %>% filter(dataset %in% mm_datasets)

# ------------------------------------------------------------------ 1. metrics
# Fold labels are canonicalised first: the fold-level rank tables use dataset x fold as paired blocks.
fold_m <- compute_fold_metrics(canonicalise_folds(pred))
pooled <- compute_pooled_metrics(pred)
write_csv(fold_m, file.path(tbl_dir, "fold_level_metrics.csv"))
write_csv(pooled, file.path(tbl_dir, "pooled_metrics.csv"))

# Cross-check the pooled metrics against the pipeline metrics.csv.
cc <- pooled %>% select(method_name, dataset, roc_auc, pr_auc, f1_score,
                        matthews_corrcoef, balanced_accuracy) %>%
  inner_join(met %>% select(method_name, dataset, roc_auc, pr_auc, f1_score,
                            matthews_corrcoef, balanced_accuracy),
             by = c("method_name", "dataset"), suffix = c("_r", "_pipe"))
cc_diff <- sapply(c("roc_auc", "pr_auc", "f1_score", "matthews_corrcoef", "balanced_accuracy"),
                  function(m) max(abs(cc[[paste0(m, "_r")]] - cc[[paste0(m, "_pipe")]]), na.rm = TRUE))
print(round(cc_diff, 5))
write_csv(tibble(metric = names(cc_diff), max_abs_diff = cc_diff),
          file.path(tbl_dir, "crosscheck_vs_pipeline.csv"))

# ------------------------------------------------------------------ 2. representatives -> 11 methods
sel <- select_representatives(pooled)
write_csv(sel$detail, file.path(tbl_dir, "representative_selection.csv"))
family_variants <- unlist(BENCH_FAMILIES, use.names = FALSE)
keep_raw <- c(unlist(sel$reps, use.names = FALSE),
              setdiff(unique(pred$method_name), family_variants))
# Order best-first by dataset-level (pooled) ROC-AUC mean rank.
pooled_rank_roc <- colMeans(rank_table(pooled, "roc_auc"), na.rm = TRUE)
keep_raw <- keep_raw[order(pooled_rank_roc[keep_raw])]
labels <- unname(label_of(keep_raw))

relabel <- function(df) df %>% filter(method_name %in% keep_raw) %>%
  mutate(method_name = factor(label_of(method_name), levels = labels))
pooled7 <- relabel(pooled); fold7 <- relabel(fold_m); pred7 <- relabel(pred)
write_csv(fold7, file.path(tbl_dir, "fold_level_metrics_7methods.csv"))

# ------------------------------------------------------------------ 3. Friedman + Nemenyi
# dataset_level: blocks are the 26 datasets (pooled OOF metric); fold_level: blocks are
# dataset x fold (130); folds of one dataset are not independent, so the fold-level CD is optimistic.
stat_metrics <- c("roc_auc", "pr_auc", "matthews_corrcoef", "balanced_accuracy")
fn_rows <- list(); mean_ranks_list <- list(); cd_fold <- list()
mean_ranks_ds <- list(); cd_ds <- list()
for (metric in stat_metrics) {
  for (scope in c("fold_level", "dataset_level")) {
    df <- if (scope == "fold_level") fold7 else pooled7
    fr <- friedman_nemenyi(rank_table(df, metric))
    fn_rows[[length(fn_rows) + 1]] <- tibble(
      metric = metric, scope = scope, chi2 = fr$chi2, p = fr$p,
      kendall_w = fr$kendall_w, cd = fr$cd, n_blocks = fr$n_blocks, k_methods = fr$k)
    mr <- tibble(method_name = names(fr$mean_ranks), mean_rank = as.numeric(fr$mean_ranks))
    if (scope == "fold_level") {
      write_csv(mr, file.path(tbl_dir, paste0("mean_ranks_", metric, ".csv")))
      mean_ranks_list[[metric]] <- fr$mean_ranks
      cd_fold[[metric]] <- fr$cd
    } else {
      write_csv(mr, file.path(tbl_dir, paste0("mean_ranks_", metric, "_dataset_level.csv")))
      mean_ranks_ds[[metric]] <- fr$mean_ranks
      cd_ds[[metric]] <- fr$cd
    }
  }
}
write_csv(bind_rows(fn_rows), file.path(tbl_dir, "friedman_nemenyi.csv"))

# ------------------------------------------------------------------ 4. no-signal datasets, calibration
ns <- pooled7 %>% group_by(dataset) %>% summarise(max_roc = max(roc_auc), .groups = "drop")
no_signal <- ns %>% filter(max_roc < 0.6) %>% pull(dataset)
calib <- calibration_by_method_dataset(pred7 %>% mutate(method_name = as.character(method_name)), labels)
write_csv(calib$summary, file.path(tbl_dir, "calibration_summary.csv"))

# ------------------------------------------------------------------ 5. dataset landscape
cohort_of <- function(d) dplyr::case_when(
  str_starts(d, "GSE") ~ "GEO", d == "rosmap" ~ "ROSMAP", str_starts(d, "momix") ~ "MOMIX",
  str_starts(d, "tcga") ~ "TCGA", TRUE ~ "Multimodal")  # clinical_omics, electrical_omics, imaging_omics
landscape <- pooled7 %>% mutate(method_name = as.character(method_name)) %>% group_by(dataset) %>%
  summarise(n_subjects = max(n), positive_prop = max(n_pos) / max(n), .groups = "drop") %>%
  mutate(source = factor(cohort_of(dataset), levels = c("GEO", "ROSMAP", "MOMIX", "TCGA", "Multimodal")))
write_csv(landscape, file.path(tbl_dir, "dataset_landscape.csv"))

# ------------------------------------------------------------------ bundle for plotting
plot_data_list <- list(
  labels = labels, keep_raw = keep_raw,
  mm_datasets = mm_datasets, no_signal = no_signal,
  pooled7 = pooled7, fold7 = fold7,
  mean_ranks = mean_ranks_list, cd_fold = cd_fold,          # fold level
  mean_ranks_ds = mean_ranks_ds, cd_ds = cd_ds,              # dataset level
  friedman = bind_rows(fn_rows),
  calibration = calib,
  representatives = sel$detail, crosscheck = cc_diff)
saveRDS(plot_data_list, file.path(outdir, "benchmark_stats_plot_data.rds"))
message("[done] wrote tables + rds to ", outdir)
