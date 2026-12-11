# ==============================================================================
# biology_report.R -- known-gene evaluation tables for 12 methods (Fig 4, Supp Fig S5, text statistics)
# Takes the feature-permutation null of all methods (known_gene_null.R; Random Forest and XGBoost with the
# weights of the sklearn-only run) and recomputes BH over all available methods per dataset (12, or 11 in
# the COVID datasets where MOGONET was not run).
#
#
# Inputs:  data/processed/biology/null/{null_results,null_cancer_summary}.csv, data/processed/biology/ranked_genes.rds
#          data/processed/real_prediction/tables/pooled_metrics_all.csv
#
# Outputs (data/processed/biology/tables/):
#   known_gene_discrimination_and_null_12methods.csv  per method x dataset: AUROC, Mann-Whitney p, permutation null, BH
#   cancer_feature_permutation_summary.csv            per method: mean null AUROC over the cancer datasets
#   cancer_across_dataset_tests.csv                   per method: Wilcoxon of the 21 cancer AUROCs vs 0.5 and of the
#                                                     top-10% ratios vs 1, BH across the 12 methods (q12, q_top10_12)
#   prediction_vs_biology_method_means.csv, prediction_vs_biology_stats.csv
#                                                     mean pooled ROC-AUC vs mean known-gene AUROC (Spearman across methods)
#   gene_score_zero_and_tie_audit.csv, zero_and_tie_summary_by_disease.csv
#                                                     zero and tied gene scores per method x dataset
# Run: Rscript src/processing/biology/biology_report.R
# ==============================================================================
suppressPackageStartupMessages({library(data.table)})
source(here::here("src/common/method_labels.R"))
ROOT <- here::here()
BIO <- file.path(ROOT, "data/processed/biology")
TAB <- file.path(BIO, "tables")
dir.create(TAB, recursive = TRUE, showWarnings = FALSE)
TREES <- c("sklearn-random_forest", "sklearn-xgboost")

# ------------------------------------------------------------------ per method x dataset, 12 methods
nl <- fread(file.path(BIO, "null/null_results.csv"))
d <- rbindlist(list(nl[!method %in% TREES], nl[method %in% TREES]))      # tree methods listed last
stopifnot(nrow(d) == 310, sum(d$method %in% TREES) == 52, !anyDuplicated(d[, .(method, dataset)]))
d[, null_source := ifelse(method %in% TREES, "recomputed from new weights; B=10000", "unchanged weights; validated original null")]
d[, available_methods_in_updated_family := uniqueN(method), by = dataset]
d[, `:=`(emp_fdr12 = p.adjust(emp_p, "BH"), mw_fdr12 = p.adjust(mw_p, "BH")), by = dataset]
d[!method %in% TREES, `:=`(emp_fdr = p.adjust(emp_p, "BH"), mw_fdr = p.adjust(mw_p, "BH")), by = dataset]
fwrite(d, file.path(TAB, "known_gene_discrimination_and_null_12methods.csv"))

# ------------------------------------------------------------------ cancer datasets: across-dataset tests, BH across 12 methods
can <- d[disease == "cancer", .(n_datasets = .N, median_auroc = median(auroc), mean_auroc = mean(auroc), n_above = sum(auroc > .5),
  p_vs_chance = suppressWarnings(wilcox.test(auroc, mu = .5, alternative = "greater")$p.value),
  median_top10 = median(top10_ratio), mean_top10 = mean(top10_ratio),
  p_top10 = suppressWarnings(wilcox.test(top10_ratio, mu = 1, alternative = "greater")$p.value)), by = method]
can[, `:=`(q12 = p.adjust(p_vs_chance, "BH"), q_top10_12 = p.adjust(p_top10, "BH"))]
fwrite(can, file.path(TAB, "cancer_across_dataset_tests.csv"))

nullcan <- fread(file.path(BIO, "null/null_cancer_summary.csv"))
nullcan[, `:=`(emp_q_signed_rank_12 = p.adjust(emp_p_signed_rank_stat, "BH"), emp_q_top10_12 = p.adjust(top10_emp_p_signed_rank_stat, "BH"))]
fwrite(nullcan, file.path(TAB, "cancer_feature_permutation_summary.csv"))

# ------------------------------------------------------------------ zero and tied gene scores
rk <- as.data.table(readRDS(file.path(BIO, "ranked_genes.rds")))
stopifnot(!anyDuplicated(rk[, .(method, dataset_name, gene)]))
sp <- rk[, {
 z = abscoef; counts = table(z); kth = sort(z, decreasing = TRUE)[min(100, .N)]
 .(n_genes = .N, known_genes = sum(known), frac_zero = mean(z == 0), frac_unique = uniqueN(z) / .N,
   frac_in_any_tie = sum(counts[counts > 1]) / .N, largest_tie_fraction = max(counts) / .N,
   top100_boundary_score = kth, top100_boundary_tie_n = sum(z == kth), top100_strictly_above_boundary = sum(z > kth))
}, by = .(method, dataset = dataset_name)]
fwrite(sp, file.path(TAB, "gene_score_zero_and_tie_audit.csv"))
sp_summary <- merge(sp, d[, .(method, dataset, disease)], by = c("method", "dataset"))[, .(n = .N,
 median_new_zero = median(frac_zero), min_new_zero = min(frac_zero), max_new_zero = max(frac_zero),
 median_tied_fraction = median(frac_in_any_tie), median_unique_fraction = median(frac_unique),
 top100_boundary_tied_datasets = sum(top100_boundary_tie_n > 1)), by = .(method, disease)]
fwrite(sp_summary, file.path(TAB, "zero_and_tie_summary_by_disease.csv"))

# ------------------------------------------------------------------ prediction vs biology (pooled out-of-fold metrics)
pm <- fread(file.path(ROOT, "data/processed/real_prediction/tables/pooled_metrics_all.csv"))
pm <- pm[!grepl("ncomp-1$|pca", method_name, ignore.case = TRUE)]
pm[, method := method_key(method_name)]
pm <- pm[, .(method, dataset, roc_auc)]
stopifnot(!anyDuplicated(pm[, .(method, dataset)]))
pv <- merge(d[disease == "cancer"], pm, by = c("method", "dataset"))
stopifnot(nrow(pv) == 252, uniqueN(pv$dataset) == 21)
ms <- pv[, .(pred_mean = mean(roc_auc), pred_se = sd(roc_auc) / sqrt(.N), bio_mean = mean(auroc), bio_se = sd(auroc) / sqrt(.N), n = .N), by = method]
fwrite(ms, file.path(TAB, "prediction_vs_biology_method_means.csv"))
ptest <- suppressWarnings(cor.test(ms$pred_mean, ms$bio_mean, method = "spearman"))
within <- pv[, .(rho = suppressWarnings(cor(roc_auc, auroc, method = "spearman"))), by = dataset]
fwrite(data.table(n_methods = nrow(ms), spearman = unname(ptest$estimate), spearman_p = ptest$p.value,
                  within_median_rho = median(within$rho), within_wilcoxon_p = suppressWarnings(wilcox.test(within$rho, mu = 0)$p.value)),
       file.path(TAB, "prediction_vs_biology_stats.csv"))
message("[done] ", TAB)
