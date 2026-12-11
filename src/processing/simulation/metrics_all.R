# Complete simulation metrics: sklearn metrics from the original exports + the non-sklearn metrics.
#
# Inputs: data/processed/simulation_multiseed_no_sklearn/tables (metrics_non_sklearn.R),
#         data/processed/delivery_audit/sim_prediction_checks.csv (audit_sklearn_delivery.py).
##
#
# Outputs (data/processed/simulation_multiseed/tables/):
#   metrics_by_rep.csv        one Prediction / Recovery value per generated dataset and method
#   metrics_mean_sd.csv       mean, sample SD, median, min, max over the 3 replicates per scenario/delta/rho
#   overview_rho_average.csv  mean over replicates, then equal-weight mean over rho (Fig 6)
#   variability_summary.csv   median, 90th percentile (type 7) and max of the replicate SDs, per metric
#   checks: coverage, oof_checks, pipeline_metric_agreement, cross_batch_fold_alignment,
#           sklearn_fold_partition_checks, excluded_single_modality_predictions; also
#           recovery_by_view_by_rep.csv and dataset_inventory.csv
suppressPackageStartupMessages({library(data.table); library(here); library(jsonlite)})
source(here::here('src/common/theme_simulation.R'))   # method_label, METHOD_LABELS, auroc
setDTthreads(2)
OLD <- here::here('data/processed/simulation_multiseed_no_sklearn/tables')
TAB <- here::here('data/processed/simulation_multiseed/tables')
dir.create(TAB,recursive=TRUE,showWarnings=FALSE)
inputs <- as.data.table(fromJSON(commandArgs(trailingOnly=TRUE)[1]))
old_metrics <- fread(file.path(OLD,'metrics_by_rep.csv'))
old_rv <- fread(file.path(OLD,'recovery_by_view_by_rep.csv'))
inventory <- fread(file.path(OLD,'dataset_inventory.csv'))[,run:=NULL]
stopifnot(nrow(inventory)==144,uniqueN(inventory$dataset)==144,
          uniqueN(old_metrics[metric=='Prediction']$method)==9,
          all(!grepl('sklearn',old_metrics$method_raw)))
parent_ids <- inventory$dataset
annotate <- function(d) {
  idx <- match(d$dataset,inventory$dataset)
  stopifnot(!anyNA(idx))
  for (v in c('scenario','dt','rho','rep','generation_seed')) set(d,j=v,value=inventory[[v]][idx])
  m <- unique(d$method_raw); d[,method:=method_label(m)[match(method_raw,m)]]
  stopifnot(!anyNA(d),all(d$method %in% METHOD_LABELS$label))
  d
}
# The sklearn exports also hold single-modality child datasets (-omic1/2/3); only the 144 parents are used.
excluded <- list()
pred <- rbindlist(lapply(seq_len(nrow(inputs[kind=='prediction'])),function(i) {
  z <- inputs[kind=='prediction'][i]; d <- fread(z$staged); setnames(d,'method_name','method_raw')
  excluded[[i]] <<- d[!dataset %in% parent_ids,.(rows=.N,datasets=uniqueN(dataset)),by=method_raw][,run:=z$run]
  d <- d[dataset %in% parent_ids]; d[,run:=z$run]; d
}))
fwrite(rbindlist(excluded),file.path(TAB,'excluded_single_modality_predictions.csv'))
pred <- annotate(pred)
stopifnot(all(pred$y %in% 0:1),all(is.finite(pred$phat)))
oof <- pred[,.(n=.N,unique_samples=uniqueN(sample_name),nf=uniqueN(fold),positives=sum(y==1),out_of_unit_interval=sum(phat<0|phat>1)),by=.(dataset,method_raw)]
stopifnot(nrow(oof)==144*4,all(oof$n==500),all(oof$unique_samples==500),all(oof$nf==5),all(oof$positives==250))
labels <- unique(pred[,.(dataset,sample_name,y)])[, .N,by=.(dataset,sample_name)]
stopifnot(all(labels$N==1))
part <- pred[,.(partition=paste(sort(sample_name,method='radix'),collapse=',')),by=.(dataset,method_raw,fold)]
partcheck <- part[,.(distinct_test_sets=uniqueN(partition)),by=dataset]
stopifnot(all(partcheck$distinct_test_sets==5))
# Same labels and CV partitions as the non-sklearn runs (hash-bound delivery audit).
audit <- fread(here::here('data/processed/delivery_audit/sim_prediction_checks.csv'))[is_parent==TRUE]
stopifnot(nrow(audit)==576,all(audit$matches_non_sklearn_labels),all(audit$matches_non_sklearn_partition))
setnames(oof,'nf','folds')
fwrite(rbindlist(list(fread(file.path(OLD,'oof_checks.csv')),oof),use.names=TRUE),file.path(TAB,'oof_checks.csv'))
fwrite(audit,file.path(TAB,'cross_batch_fold_alignment.csv'))
fwrite(partcheck,file.path(TAB,'sklearn_fold_partition_checks.csv'))
keys <- c('dataset','scenario','dt','rho','rep','generation_seed','method_raw','method','run')
perf <- pred[,.(value=auroc(phat,y==1)),by=keys][,metric:='Prediction']
pipe <- rbindlist(lapply(inputs[kind=='pipeline_metrics']$staged,fread))
cmp <- merge(perf,pipe,by.x=c('dataset','method_raw'),by.y=c('dataset','method_name'))
cmp[,difference:=value-roc_auc]
stopifnot(nrow(cmp)==nrow(perf),all(abs(cmp$difference)<=.000501))
fwrite(rbindlist(list(fread(file.path(OLD,'pipeline_metric_agreement.csv')),
  cmp[,.(dataset,method_raw,recomputed_auc=value,pipeline_auc=roc_auc,difference)])),file.path(TAB,'pipeline_metric_agreement.csv'))
rm(pred,pipe,part,labels); invisible(gc())
feat <- list()
for(i in seq_len(nrow(inputs[kind=='feature']))) {
  z <- inputs[kind=='feature'][i]; message('sklearn feature metrics: ',z$run)
  f <- fread(z$staged,select=c('feature','feature_type','view','coef','method','dataset_name'))
  setnames(f,c('method','dataset_name'),c('method_raw','dataset'))
  stopifnot(all(f$dataset %in% parent_ids)); f[,run:=z$run]; f <- annotate(f)
  stopifnot(all(is.finite(f$coef)),all(f$feature_type %in% c('real','noise')),
            all(grepl('_true_',f$feature)==(f$feature_type=='real')),
            all(f$view %in% paste0('omic',1:3)))
  dup <- f[, .N,by=.(dataset,method_raw,view,feature)]; stopifnot(all(dup$N==1))
  f[,view_raw:=view]
  rv <- f[,.(value=auroc(abs(coef),feature_type=='real'),n_features=.N,n_real=sum(feature_type=='real'),frac_zero=mean(coef==0),view_raw=unique(view_raw)),by=c(keys,'view')]
  stopifnot(all(rv$n_features==3000),all(rv[dt>0]$n_real==300),all(rv[dt==0]$n_real==0))
  feat[[i]] <- rv; rm(f,dup); invisible(gc())
}
new_rv <- rbindlist(feat)
rec <- new_rv[,.(value=if(.N==3 && all(is.finite(value)))mean(value) else NA_real_,n_views=.N),by=keys][,metric:='Recovery']
stopifnot(nrow(rec)==144*3,all(rec$n_views==3),all(is.na(rec[dt==0]$value)),all(is.finite(rec[dt>0]$value)))
all <- rbindlist(list(old_metrics,perf,rec),fill=TRUE)
rv <- rbindlist(list(old_rv,new_rv),use.names=TRUE)
coverage <- all[,.(datasets=uniqueN(dataset),settings=uniqueN(paste(scenario,dt,rho)),rows=.N),by=.(metric,method)]
stopifnot(nrow(coverage)==25,all(coverage$datasets==144),all(coverage$rows==144),
          uniqueN(all[metric=='Prediction']$method)==13,uniqueN(all[metric=='Recovery']$method)==12,
          all(all[, .N,by=.(dataset,method,metric)]$N==1))
fwrite(coverage,file.path(TAB,'coverage.csv')); fwrite(rv,file.path(TAB,'recovery_by_view_by_rep.csv'))
fwrite(all,file.path(TAB,'metrics_by_rep.csv')); fwrite(inventory,file.path(TAB,'dataset_inventory.csv'))
sm <- all[,.(mean=mean(value),sd=sd(value),median=median(value),min=min(value),max=max(value),n_rep=.N),by=.(metric,method,scenario,dt,rho)]
stopifnot(all(sm$n_rep==3)); fwrite(sm,file.path(TAB,'metrics_mean_sd.csv'))
ov <- sm[,.(mean=mean(mean)),by=.(metric,method,scenario,dt)]
fwrite(ov,file.path(TAB,'overview_rho_average.csv'))
fwrite(sm[is.finite(sd),.(n_settings=.N,median_sd=median(sd),max_sd=max(sd),n_sd_gt_005=sum(sd>.05),
                          p90_sd=quantile(sd,.9,names=FALSE)),by=metric],
       file.path(TAB,'variability_summary.csv'))
