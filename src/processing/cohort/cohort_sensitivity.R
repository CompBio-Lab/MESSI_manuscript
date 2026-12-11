#!/usr/bin/env Rscript
# Dataset-collection sensitivity of the bulk ranking (11 fixed methods, DIABLO-N and RGCCA-F variants).
# Five dataset sets, two designs; no model is refitted, only the per-dataset pooled metrics are re-ranked:
#   collection_exclusion  all 26 | without the 10 MOMIX datasets (16) | without the 10 TCGA datasets (16)
#   targeted_exclusion    all 26 | without momix-melanoma + momix-kidney (24) | without tcga-skcm + tcga-kirc (24)
#                         (the two dataset pairs that share TCGA participants, audit_prediction_ids.py)
#
#
# For each set and metric: Friedman test, Kendall's W, Nemenyi CD and mean ranks.
#
# Inputs:  data/processed/real_prediction/tables/bulk_pooled_metrics.csv (RF 500 trees; XGBoost 500 rounds,
#            depth 3, learning rate 0.1; no nested CV)
#          data/processed/benchmark_stats/tables/dataset_landscape.csv
#          data/processed/cohort_overlap_audit/pairwise_participant_overlap.csv
#
#
# Outputs: data/processed/cohort_sensitivity/<design>/tables/{dataset_membership,friedman_nemenyi,mean_ranks,
#            rank_changes,rank_agreement_descriptive,nemenyi_pairwise,nemenyi_pair_summary}.csv
#          targeted_exclusion only: identified_overlap_check.csv, nemenyi_decision_changes.csv
#          data/processed/cohort_sensitivity/{mean_ranks_all_five_sets,dataset_membership,
#            friedman_nemenyi_all_sets,rank_agreement}.csv (both designs together; read by S10)
suppressPackageStartupMessages({library(here); library(dplyr); library(tidyr); library(readr)})
source(here::here("src/common/benchmark_stats_utils.R"))
root <- here::here("data/processed/cohort_sensitivity")

methods <- c("sklearn-Logit-empty", "sklearn-XGBoost-empty",
  "sklearn-Random_Forest-empty", "sklearn-MLP-empty", "diablo-null_ncomp-2",
  "rgcca-full_ncomp-2", "mofa", "integrao", "cooperative_learning",
  "caret_multimodal", "mogonet")
metrics <- c("roc_auc", "pr_auc", "matthews_corrcoef", "balanced_accuracy")

raw <- read_csv(here::here("data/processed/real_prediction/tables/bulk_pooled_metrics.csv"), show_col_types = FALSE)
meta <- read_csv(here::here("data/processed/benchmark_stats/tables/dataset_landscape.csv"), show_col_types = FALSE) %>%
  mutate(collection = case_when(source == "TCGA" ~ "TCGA", source == "MOMIX" ~ "MOMIX", TRUE ~ "Other"))
stopifnot(!anyDuplicated(meta$dataset), nrow(meta) == 26L,
  sum(meta$collection == "TCGA") == 10L, sum(meta$collection == "MOMIX") == 10L)
selected <- raw %>% filter(method_name %in% methods)
stopifnot(!anyDuplicated(selected[c("dataset", "method_name")]),
  setequal(selected$dataset, meta$dataset), nrow(selected) == 26L * 11L,
  all(is.finite(as.matrix(selected[, metrics]))))
if ("n" %in% names(selected)) {   # every method scored on all samples of each dataset
  count_check <- selected %>% group_by(dataset) %>% summarise(n_min = min(n), n_max = max(n), .groups = "drop") %>%
    left_join(meta %>% select(dataset, n_subjects), by = "dataset")
  stopifnot(all(count_check$n_min == count_check$n_max), all(count_check$n_max == count_check$n_subjects))
}

designs <- list(
  collection_exclusion = list(all_26 = meta$dataset,
    exclude_MOMIX = meta$dataset[meta$collection != "MOMIX"],
    exclude_TCGA = meta$dataset[meta$collection != "TCGA"]),
  targeted_exclusion = list(all_26 = meta$dataset,
    exclude_MOMIX_pair = setdiff(meta$dataset, c("momix-melanoma", "momix-kidney")),
    exclude_TCGA_pair = setdiff(meta$dataset, c("tcga-skcm", "tcga-kirc"))))
stopifnot(lengths(designs$targeted_exclusion) == c(26L, 24L, 24L))

run_design <- function(design, sets) {
  out <- file.path(root, design, "tables")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write_tbl <- function(x, name) write_csv(x, file.path(out, paste0(name, ".csv")))
  membership <- bind_rows(lapply(names(sets), function(s) meta %>% mutate(analysis_set = s, included = dataset %in% sets[[s]])))
  write_tbl(membership, "dataset_membership")
  stat_rows <- rank_rows <- pair_rows <- list()
  for (s in names(sets)) for (metric in metrics) {
    dat <- selected %>% filter(dataset %in% sets[[s]])
    rk <- rank_table(dat, metric)
    stopifnot(nrow(rk) == length(sets[[s]]), ncol(rk) == length(methods), !anyNA(rk))
    test <- friedman_nemenyi(rk)
    stat_rows[[length(stat_rows) + 1]] <- tibble(analysis_set = s, metric = metric,
      chi2 = test$chi2, p = test$p, kendall_w = test$kendall_w,
      cd = test$cd, n_datasets = test$n_blocks, k_methods = test$k)
    rank_rows[[length(rank_rows) + 1]] <- tibble(analysis_set = s, metric = metric, method_name = names(test$mean_ranks),
      method = bench_label(names(test$mean_ranks)), mean_rank = unname(test$mean_ranks))
    pair_rows[[length(pair_rows) + 1]] <- bind_rows(lapply(combn(methods, 2, simplify = FALSE), function(pair) {
      gap <- unname(test$mean_ranks[pair[2]] - test$mean_ranks[pair[1]])
      tibble(analysis_set = s, metric = metric, method_a = bench_label(pair[1]), method_b = bench_label(pair[2]),
        mean_rank_b_minus_a = gap, cd = test$cd, exceeds_cd = abs(gap) > test$cd)
    }))
  }
  stats <- bind_rows(stat_rows); ranks <- bind_rows(rank_rows); pair_table <- bind_rows(pair_rows)
  write_tbl(stats, "friedman_nemenyi")
  write_tbl(ranks, "mean_ranks")
  write_tbl(pair_table, "nemenyi_pairwise")
  write_tbl(pair_table %>% group_by(analysis_set, metric) %>%
    summarise(n_pairs_exceeding_cd = sum(exceeds_cd), n_pairs = n(), .groups = "drop"), "nemenyi_pair_summary")
  rank_change <- ranks %>% filter(analysis_set != "all_26") %>%
    left_join(ranks %>% filter(analysis_set == "all_26") %>% select(metric, method_name, all26_rank = mean_rank),
      by = c("metric", "method_name")) %>% mutate(delta_rank_from_all26 = mean_rank - all26_rank)
  write_tbl(rank_change, "rank_changes")
  rank_agreement <- rank_change %>% group_by(analysis_set, metric) %>%
    summarise(spearman_rho_vs_all26 = cor(mean_rank, all26_rank, method = "spearman"),
      max_abs_rank_change = max(abs(delta_rank_from_all26)), .groups = "drop")
  write_tbl(rank_agreement, "rank_agreement_descriptive")
  if (design == "targeted_exclusion") {
    # no retained pair of datasets shares an identified participant
    overlap <- read_csv(here::here("data/processed/cohort_overlap_audit/pairwise_participant_overlap.csv"), show_col_types = FALSE)
    stopifnot(nrow(overlap) == 190L, all(overlap$identifier_coverage_complete))
    overlap_checks <- bind_rows(lapply(names(sets), function(s) {
      included <- overlap %>% filter(dataset_a %in% sets[[s]], dataset_b %in% sets[[s]])
      tibble(analysis_set = s, audited_dataset_pairs_retained = nrow(included),
        retained_pairs_with_shared_identifiers = sum(included$overlapping_participant_ids > 0),
        summed_pairwise_shared_identifiers = sum(included$overlapping_participant_ids),
        audit_scope = "supplied identifier audit; new metrics require unchanged sample IDs or an updated audit")
    }))
    stopifnot(all(overlap_checks$retained_pairs_with_shared_identifiers[overlap_checks$analysis_set != "all_26"] == 0L))
    write_tbl(overlap_checks, "identified_overlap_check")
    pair_changes <- pair_table %>% filter(analysis_set != "all_26") %>%
      left_join(pair_table %>% filter(analysis_set == "all_26") %>%
        select(metric, method_a, method_b, all26_exceeds_cd = exceeds_cd,
          all26_rank_gap = mean_rank_b_minus_a), by = c("metric", "method_a", "method_b")) %>%
      mutate(decision_changed = exceeds_cd != all26_exceeds_cd)
    write_tbl(pair_changes %>% filter(decision_changed), "nemenyi_decision_changes")
  }
}
for (d in names(designs)) run_design(d, designs[[d]])

# both designs together (the all_26 rows are shared); targeted design first; read back from the
# written tables so the combined values are exactly the per-design CSV values
both <- function(x) bind_rows(lapply(c("targeted_exclusion", "collection_exclusion"), function(d)
  read_csv(file.path(root, d, "tables", paste0(x, ".csv")), show_col_types = FALSE)))
membership <- both("dataset_membership") %>% distinct()
stopifnot(nrow(membership) == 26 * 5)
stats <- both("friedman_nemenyi") %>% distinct()
write_csv(both("mean_ranks") %>% distinct(), file.path(root, "mean_ranks_all_five_sets.csv"))
write_csv(membership, file.path(root, "dataset_membership.csv"))
write_csv(stats, file.path(root, "friedman_nemenyi_all_sets.csv"))
write_csv(both("rank_agreement_descriptive"), file.path(root, "rank_agreement.csv"))
print(stats %>% filter(metric == "roc_auc"), n = Inf)
message("[done] cohort sensitivity tables -> ", root)
