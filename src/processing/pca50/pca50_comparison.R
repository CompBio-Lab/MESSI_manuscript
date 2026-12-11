#!/usr/bin/env Rscript
# Raw concatenation vs PCA50 (each modality reduced to 50 PCs fitted on the training fold) for the
# four sklearn classifiers. All metrics are recomputed from the out-of-fold predictions; samples,
# labels and folds are checked to be identical between the two variants.
#
#
# Inputs:  data/processed/real_prediction/inputs/merged_predictions.csv  (raw concatenation)
#          data/processed/data_receipt/pca50_oof_predictions.csv         (PCA50)
#          data/processed/benchmark_stats/tables/dataset_landscape.csv   (26 bulk datasets)
#
# Outputs: data/processed/pca50_comparison/tables/
#            bulk_paired_metrics.csv        per bulk dataset x classifier x metric: Raw, PCA50, delta
#            pseudobulk_paired_metrics.csv  the three pseudobulk datasets (descriptive only)
#            bulk_auroc_summary.csv         per classifier: medians, bootstrap CIs, win counts, paired
#                                           Wilcoxon p, sign-test p, Holm-adjusted p (AUROC endpoint)
suppressPackageStartupMessages({library(here)})
source(here::here("src/common/benchmark_stats_utils.R"))
out <- here::here("data/processed/pca50_comparison")
dir.create(file.path(out, "tables"), recursive = TRUE, showWarnings = FALSE)
wr <- function(d, n) write_csv(d, file.path(out, "tables", paste0(n, ".csv")))
raw_path <- here::here("data/processed/real_prediction/inputs/merged_predictions.csv")
pca_path <- here::here("data/processed/data_receipt/pca50_oof_predictions.csv")
bulk <- read_csv(here::here("data/processed/benchmark_stats/tables/dataset_landscape.csv"), show_col_types = FALSE)$dataset
sc <- c("covid_multiomics", "covid_organ", "htx_cell_views")
methods <- c("sklearn-Logit-empty", "sklearn-XGBoost-empty", "sklearn-Random_Forest-empty", "sklearn-MLP-empty")
raw <- read_csv(raw_path, show_col_types = FALSE) %>% filter(dataset %in% c(bulk, sc), method_name %in% methods)
pca <- read_csv(pca_path, show_col_types = FALSE) %>% mutate(method_name = sub("-pca50$", "-empty", method_name))
keys <- c("dataset", "method_name", "sample_name")
stopifnot(length(bulk) == 26, n_distinct(bulk) == 26, nrow(raw) == 22680, nrow(pca) == 22680,
          !anyDuplicated(raw[keys]), !anyDuplicated(pca[keys]),
          nrow(anti_join(raw, pca, by = keys)) == 0, nrow(anti_join(pca, raw, by = keys)) == 0)
paired <- inner_join(raw, pca, by = keys, suffix = c("_raw", "_pca"))
stopifnot(all(paired$y_raw == paired$y_pca), all(paired$fold_raw == paired$fold_pca),
          all(raw$y %in% 0:1), all(is.finite(c(raw$phat, pca$phat))),
          all(c(raw$phat, pca$phat) >= 0 & c(raw$phat, pca$phat) <= 1))
checks <- paired %>% group_by(dataset, method_name) %>%
  summarise(n = n(), n_folds = n_distinct(fold_raw), n_positive = sum(y_raw), .groups = "drop")
stopifnot(nrow(checks) == 116, all(checks$n_folds == 5), all(checks$n_positive > 0 & checks$n_positive < checks$n))
metrics <- bind_rows(compute_pooled_metrics(raw) %>% mutate(variant = "Raw"),
                     compute_pooled_metrics(pca) %>% mutate(variant = "PCA50")) %>%
  mutate(classifier = method_label(method_name), stratum = ifelse(dataset %in% bulk, "bulk", "pseudobulk"))
stopifnot(nrow(metrics) == 232, all(is.finite(as.matrix(metrics[, BENCH_METRICS]))))
wide <- metrics %>% select(dataset, method_name, classifier, stratum, variant, all_of(BENCH_METRICS)) %>%
  pivot_longer(all_of(BENCH_METRICS), names_to = "metric", values_to = "value") %>%
  pivot_wider(names_from = variant, values_from = value) %>% mutate(delta = Raw - PCA50)
wr(wide %>% filter(stratum == "bulk"), "bulk_paired_metrics")
wr(wide %>% filter(stratum == "pseudobulk"), "pseudobulk_paired_metrics")


# Differences are rounded (12 digits) only for tie/zero detection; p-values are never rounded before Holm.
set.seed(20261207)
summary <- wide %>% filter(stratum == "bulk", metric == "roc_auc") %>% group_by(classifier, method_name) %>%
  group_modify(~ {
    d <- .x$delta; dr <- round(d, 12); nz <- dr[dr != 0]
    wt <- wilcox.test(dr, mu = 0, alternative = "two.sided", exact = FALSE, correct = TRUE)
    boot <- replicate(10000, {z <- sample(d, length(d), replace = TRUE); c(mean(z), median(z))})
    ci <- apply(boot, 1, quantile, probs = c(.025, .975), names = FALSE)
    ranks <- rank(abs(nz)); rbc <- sum(sign(nz) * ranks) / sum(ranks)
    q <- quantile(d, c(.25, .5, .75)); iqr <- IQR(d)
    tibble(n = length(d), median_raw = median(.x$Raw), median_pca50 = median(.x$PCA50),
      median_delta = median(d), median_ci_low = ci[1, 2], median_ci_high = ci[2, 2],
      mean_raw = mean(.x$Raw), mean_pca50 = mean(.x$PCA50), mean_delta = mean(d),
      mean_ci_low = ci[1, 1], mean_ci_high = ci[2, 1], sd_delta = sd(d),
      raw_wins = sum(dr > 0), ties = sum(dr == 0), pca50_wins = sum(dr < 0),
      W_plus = unname(wt$statistic), p = wt$p.value, rank_biserial = rbc,
      q25_delta = q[1], q75_delta = q[3], min_delta = min(d), max_delta = max(d),
      bowley_skewness = ifelse(iqr > 0, (q[3] + q[1] - 2 * q[2]) / iqr, NA_real_),
      tukey_outlier_count = sum(d < q[1] - 1.5 * iqr | d > q[3] + 1.5 * iqr),
      sign_p = binom.test(sum(dr > 0), length(nz), p = .5)$p.value)
  }) %>% ungroup() %>% mutate(p_holm = p.adjust(p, "holm"), sign_p_holm = p.adjust(sign_p, "holm"))
wr(summary, "bulk_auroc_summary")
print(as.data.frame(summary))
