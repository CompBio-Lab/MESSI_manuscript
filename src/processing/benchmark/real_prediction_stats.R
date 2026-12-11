#!/usr/bin/env Rscript
# Real-data benchmark statistics from the merged out-of-fold predictions (original runs with the
# Logistic/MLP/Random Forest/XGBoost groups replaced by the audited sklearn re-run).
#   - pooled metrics for all datasets (26 bulk, 3 pseudobulk single-cell, per-view children)
#   - Friedman + Nemenyi and mean ranks over the 26 bulk datasets (11 fixed methods), for the
#     original ("submitted") and the merged ("updated") predictions
#   - integration gain against Logistic single-view references (one-sample Wilcoxon, Holm)
#   - plot data for the bulk figures (pooled metrics, calibration, dataset-level ranks and CD)
#
#
# Input: data/processed/real_prediction/inputs/{merged,submitted}_predictions.csv
#        (src/processing/benchmark/prepare_real_predictions.py),
#        data/processed/benchmark_stats/tables/dataset_landscape.csv (submitted_benchmark_stats.R)
#
# Output: data/processed/real_prediction/tables/*.csv, data/processed/real_prediction/benchmark_stats_plot_data.rds
#
# Usage: Rscript src/processing/benchmark/real_prediction_stats.R


suppressPackageStartupMessages({library(here)})
source(here::here('src/common/benchmark_stats_utils.R'))
out <- here::here('data/processed/real_prediction')
dir.create(file.path(out,'tables'),recursive=TRUE,showWarnings=FALSE)
wr <- function(d,n) write_csv(d,file.path(out,'tables',paste0(n,'.csv')))
methods <- c('sklearn-Logit-empty','sklearn-XGBoost-empty','sklearn-Random_Forest-empty',
 'sklearn-MLP-empty','diablo-null_ncomp-2','rgcca-full_ncomp-2','mofa','integrao',
 'cooperative_learning','caret_multimodal','mogonet')
rank_metrics <- c('roc_auc','pr_auc','matthews_corrcoef','balanced_accuracy')
gain_metrics <- c('roc_auc','pr_auc','f1_score')
bulk <- read_csv(here::here('data/processed/benchmark_stats/tables/dataset_landscape.csv'),show_col_types=FALSE)$dataset
sc <- c('covid_multiomics','covid_organ','htx_cell_views')
pred <- read_csv(file.path(out,'inputs/merged_predictions.csv'),show_col_types=FALSE)
oldpred <- read_csv(file.path(out,'inputs/submitted_predictions.csv'),show_col_types=FALSE)

# ---- pooled metrics
pooled <- compute_pooled_metrics(pred)
old <- compute_pooled_metrics(oldpred)
stopifnot(!anyDuplicated(pooled[c('method_name','dataset')]),all(is.finite(as.matrix(pooled[,BENCH_METRICS]))))
wr(pooled,'pooled_metrics_all')
wr(pooled %>% filter(dataset %in% bulk),'bulk_pooled_metrics')
wr(pooled %>% filter(dataset %in% sc),'pseudobulk_pooled_metrics')
wr(tibble(method_name=methods,method=bench_label(methods),integration_class=bench_class(methods)),'fixed_representatives')
# MOGONET has no prediction for the two COVID datasets; every other method x dataset cell exists.
selected <- pooled %>% filter(method_name %in% methods,dataset %in% c(bulk,sc))
missing <- tidyr::expand_grid(dataset=c(bulk,sc),method_name=methods) %>% anti_join(selected,by=c('dataset','method_name'))
stopifnot(nrow(missing)==2,all(missing$method_name=='mogonet'),setequal(missing$dataset,c('covid_multiomics','covid_organ')))
# Only the Random Forest and XGBoost scores differ from the original predictions.
delta <- pooled %>% pivot_longer(all_of(BENCH_METRICS),names_to='metric',values_to='updated') %>%
 inner_join(old %>% pivot_longer(all_of(BENCH_METRICS),names_to='metric',values_to='submitted'),
 by=c('method_name','dataset','metric','n','n_pos')) %>% mutate(delta=updated-submitted)
stopifnot(all(abs(delta$delta[!delta$method_name %in% c('sklearn-XGBoost-empty','sklearn-Random_Forest-empty')])<1e-12))

# ---- Friedman + Nemenyi, mean ranks (26 bulk datasets, 11 methods)
allranks <- list(); allstats <- list()
for(version in c('submitted','updated')) {
 d <- if(version=='updated') pooled else old
 d <- d %>% filter(dataset %in% bulk,method_name %in% methods)
 for(m in rank_metrics) {
   ranks <- rank_table(d,m); f <- friedman_nemenyi(ranks)
   allranks[[paste(version,m)]] <- tibble(version=version,metric=m,method_name=names(f$mean_ranks),method=bench_label(names(f$mean_ranks)),mean_rank=as.numeric(f$mean_ranks))
   allstats[[paste(version,m)]] <- tibble(version=version,metric=m,n_blocks=f$n_blocks,k_methods=f$k,chi2=f$chi2,p=f$p,kendall_w=f$kendall_w,cd=f$cd)
 }
}
allranks <- bind_rows(allranks); allstats <- bind_rows(allstats)
wr(allranks,'bulk_mean_ranks_old_new'); wr(allstats,'bulk_friedman_nemenyi_old_new')
wr(allranks %>% filter(version=='updated',metric=='roc_auc') %>% transmute(method_name=method,mean_rank),
 'mean_ranks_roc_auc_dataset_level')

# ---- integration gain against Logistic single-view references
single <- bind_rows(lapply(c(bulk,sc),function(ds) pooled %>%
 filter(method_name=='sklearn-Logit-empty',str_starts(dataset,paste0(ds,'-'))) %>%
 mutate(parent=ds,view=substring(dataset,nchar(ds)+2))))
stopifnot(nrow(single)==103)
ref <- single %>% group_by(dataset=parent) %>% summarise(n_views=n(),
 across(all_of(gain_metrics),list(best=max,mean=mean),.names='{.col}_singlemod_{.fn}'),.groups='drop')
gains <- pooled %>% filter(method_name %in% methods,dataset %in% c(bulk,sc)) %>%
 select(method_name,dataset,all_of(gain_metrics)) %>% pivot_longer(all_of(gain_metrics),names_to='metric',values_to='score') %>%
 inner_join(ref %>% pivot_longer(-c(dataset,n_views),names_to=c('metric','reference'),names_pattern='(.*)_singlemod_(.*)',values_to='reference_score'),by=c('dataset','metric')) %>%
 mutate(gain=score-reference_score,version='updated',cohort=if_else(dataset %in% bulk,'bulk26','pseudobulk3'),method=bench_label(method_name))
# One-sample Wilcoxon signed-rank test of the gain against 0; Holm over the 11 methods per metric x reference.
gain_tests <- gains %>% filter(cohort=='bulk26') %>% group_by(version,metric,reference,method_name,method) %>%
 summarise(n=n(),median_gain=median(gain),mean_gain=mean(gain),q25=quantile(gain,.25),q75=quantile(gain,.75),wins=sum(gain>0),
 p=suppressWarnings(wilcox.test(gain,mu=0)$p.value),.groups='drop') %>%
 group_by(version,metric,reference) %>% mutate(p_holm=p.adjust(p,'holm'),positive_significant=median_gain>0 & p_holm<.05) %>% ungroup()
wr(gain_tests %>% mutate(method_name=method,reference=recode(reference,mean='vs mean modality',best='vs best modality')),
 'integration_gain_tests')
# Wide per method x dataset table (bulk): scores, gain vs best (<metric>_gain) and vs mean (<metric>_gain_mean).
g <- gains %>% filter(cohort=='bulk26')
scores <- g %>% distinct(method_name,method,dataset,metric,score) %>%
 pivot_wider(names_from=metric,values_from=score)
deltas <- g %>% mutate(key=paste0(metric,if_else(reference=='mean','_gain_mean','_gain'))) %>%
 select(method_name,dataset,key,gain) %>% pivot_wider(names_from=key,values_from=gain)
wide <- inner_join(scores,deltas,by=c('method_name','dataset')) %>%
 mutate(method_raw=method_name,method_name=method,method_class=bench_class(method_raw),main_text=TRUE)
wr(wide,'integration_gain')

# ---- plot data for the bulk figures (26 datasets, 11 methods, display labels)
perf <- read_csv(file.path(out,'tables/bulk_pooled_metrics.csv'),show_col_types=FALSE)
pooled7 <- perf %>% filter(method_name %in% methods) %>% mutate(method_name=bench_label(method_name))
pred7 <- pred %>% filter(dataset %in% bulk,method_name %in% methods) %>% mutate(method_name=bench_label(method_name))
cal <- calibration_by_method_dataset(pred7,bench_label(methods))
fr_metrics <- c('roc_auc','pr_auc','matthews_corrcoef','balanced_accuracy','f1_score')
fr <- setNames(lapply(fr_metrics,function(m)friedman_nemenyi(rank_table(pooled7,m))),fr_metrics)
stats <- bind_rows(lapply(names(fr),function(m)tibble(metric=m,scope='dataset_level',p=fr[[m]]$p)))
D <- list(pooled7=pooled7,calibration=cal,mm_datasets=bulk,friedman=stats,
 mean_ranks_ds=lapply(fr,`[[`,'mean_ranks'),cd_ds=lapply(fr,`[[`,'cd'))
saveRDS(D,file.path(out,'benchmark_stats_plot_data.rds'))
message('[done] real-data prediction tables -> ',out)
