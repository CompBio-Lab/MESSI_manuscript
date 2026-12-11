# ==============================================================================
# Integration gain of the submitted bulk runs (data/raw/real/oct2026/{bulk,multimodal}; messi_runs()).
# For every multimodal dataset, each method is compared against a single-modality baseline:
# logistic regression (sklearn-Logit, default settings) fitted on one view at a time (the
# pipeline's per-view child datasets, e.g. momix-aml -> momix-aml-{exp,methy,mirna}).
#   *_singlemod_best = max over views, *_singlemod_mean = mean over views
#   gain = metric(multimodal) - best single view; gain_mean = metric(multimodal) - mean single view
#
# Metrics are pooled out-of-fold metrics.
# Significance: one-sample Wilcoxon signed-rank test of the gain against 0 per method, Holm
# correction over the 11 methods within each metric x reference.
#
#
# Outputs (data/processed/benchmark_stats/tables/):
#   integration_single_view_scores.csv  per dataset x view logistic scores
#   integration_singlemod_ref.csv       per dataset: n views, best/mean/min single view, spread
#   integration_gain.csv                per method (all variants) x dataset
#   integration_gain_tests.csv          Wilcoxon + Holm per method
#
# Usage: Rscript src/processing/benchmark/submitted_integration_gain.R
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr)
  library(tibble); library(here)
})
source(here::here("src/common/benchmark_stats_utils.R"))

TBL <- here::here("data/processed/benchmark_stats/tables")
dir.create(TBL, recursive = TRUE, showWarnings = FALSE)

is_sklearn <- function(m) str_detect(m, "^sklearn")
GAIN_METRICS <- c("roc_auc", "pr_auc", "f1_score")
SINGLE_MOD_METHOD <- "sklearn-Logit-empty"
REPRESENTATIVE <- c("diablo-null_ncomp-2", "rgcca-full_ncomp-2")

# ------------------------------------------------------------------ pooled metrics (all datasets)
pred <- read_runs("all_langs-result.csv") %>% distinct(sample_name, y, phat, method_name, dataset, fold)
pooled_all <- compute_pooled_metrics(pred)

mm <- pred %>% group_by(dataset) %>%
  summarise(n_int = sum(!is_sklearn(unique(method_name))), .groups = "drop") %>%
  filter(n_int > 0) %>% pull(dataset)
stopifnot("expected 26 multimodal datasets" = length(mm) == 26)
children_of <- function(D) {
  cand <- setdiff(unique(pooled_all$dataset), mm)
  cand[str_starts(cand, paste0(D, "-"))]
}
child_map <- setNames(lapply(mm, children_of), mm)

# ------------------------------------------------------------------ single-modality reference
single_view <- bind_rows(lapply(mm, function(D) {
  ch <- child_map[[D]]; if (length(ch) == 0) return(NULL)
  pooled_all %>% filter(dataset %in% ch, method_name == SINGLE_MOD_METHOD) %>%
    transmute(parent = D, view = str_remove(dataset, paste0("^", D, "-")),
              across(all_of(GAIN_METRICS)))
}))
singlemod_ref <- single_view %>% group_by(dataset = parent) %>%
  summarise(n_views = n(),
            across(all_of(GAIN_METRICS),
                   list(best = ~ max(.x, na.rm = TRUE), mean = ~ mean(.x, na.rm = TRUE),
                        min = ~ min(.x, na.rm = TRUE)),
                   .names = "{.col}_singlemod_{.fn}"),
            best_view_roc = view[which.max(roc_auc)], .groups = "drop") %>%
  mutate(roc_auc_spread = roc_auc_singlemod_best - roc_auc_singlemod_mean,
         pr_auc_spread  = pr_auc_singlemod_best - pr_auc_singlemod_mean)
write_csv(singlemod_ref, file.path(TBL, "integration_singlemod_ref.csv"))
write_csv(single_view, file.path(TBL, "integration_single_view_scores.csv"))

# ------------------------------------------------------------------ gain per method
gain <- pooled_all %>% filter(dataset %in% singlemod_ref$dataset) %>%
  select(method_raw = method_name, dataset, all_of(GAIN_METRICS)) %>%
  inner_join(singlemod_ref %>% select(dataset, n_views, ends_with("_best"), ends_with("_mean"),
                                      roc_auc_spread),
             by = "dataset") %>%
  mutate(method_name = bench_label(method_raw, collapse = FALSE),
         method_class = bench_class(method_raw),
         main_text = !(method_raw %in% unlist(BENCH_FAMILIES)) | method_raw %in% REPRESENTATIVE,
         .before = 1)
gain$method_name[gain$main_text] <- bench_label(gain$method_raw[gain$main_text], collapse = TRUE)
for (m in GAIN_METRICS) {
  gain[[paste0(m, "_gain")]]      <- gain[[m]] - gain[[paste0(m, "_singlemod_best")]]
  gain[[paste0(m, "_gain_mean")]] <- gain[[m]] - gain[[paste0(m, "_singlemod_mean")]]
}
write_csv(gain, file.path(TBL, "integration_gain.csv"))

# ------------------------------------------------------------------ one-sample Wilcoxon vs 0, Holm
gain_long <- gain %>% filter(main_text) %>%
  select(method_name, method_class, dataset, ends_with("_gain"), ends_with("_gain_mean")) %>%
  pivot_longer(-c(method_name, method_class, dataset), names_to = "key", values_to = "gain") %>%
  mutate(metric = str_extract(key, paste(GAIN_METRICS, collapse = "|")),
         reference = if_else(str_detect(key, "_mean$"), "vs mean modality", "vs best modality"))
gain_tests <- gain_long %>%
  group_by(method_name, method_class, metric, reference) %>%
  summarise(n = sum(!is.na(gain)),
            median_gain = median(gain, na.rm = TRUE),
            mean_gain = mean(gain, na.rm = TRUE),
            q25 = quantile(gain, 0.25, na.rm = TRUE), q75 = quantile(gain, 0.75, na.rm = TRUE),
            wins = sum(gain > 0, na.rm = TRUE),
            win_rate = mean(gain > 0, na.rm = TRUE),
            p = tryCatch(suppressWarnings(wilcox.test(gain, mu = 0)$p.value),
                         error = function(e) NA_real_),
            .groups = "drop") %>%
  group_by(metric, reference) %>%
  mutate(p_holm = p.adjust(p, method = "holm")) %>%
  ungroup() %>% arrange(metric, reference, desc(median_gain))
write_csv(gain_tests, file.path(TBL, "integration_gain_tests.csv"))
message("[done] integration gain tables -> ", TBL)
