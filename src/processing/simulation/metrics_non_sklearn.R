# Simulation metrics for the nine non-sklearn methods: one metric per generated dataset (replicates never pooled).
# Run (from the repository): Rscript src/processing/simulation/metrics_non_sklearn.R   (no arguments)
# Input: the Nextflow run folders under data/raw/simulation/dec2026/no_sklearn/<run>/ (SIM_NO_SKLEARN in
# src/common/paths.R); each run must hold exactly one all_langs-result.csv, all_feature_selection_results.csv
# and metrics.csv, which are read in place and hashed (sha256) into input_provenance.json.
# Scenario, dt, rho, replicate and generation seed are parsed from the dataset IDs
# (e.g. S2_batch_n-500_p-3000_dt-3_rho-0_rep-01_gseed-30100) and checked against the design grid:
# 4 scenarios x 4 dt x 3 rho x 3 replicates, seeds 30001-30144 in that order.
# Prediction = pooled out-of-fold ROC-AUC; Recovery = mean of the three within-view AUROCs of |weight|
# for true versus noise features (undefined at delta = 0).
# Output: data/processed/simulation_multiseed_no_sklearn/
#   input_provenance.json   run, kind, repository-relative source, bytes and sha256 of every input file
#                           (read by audit_sklearn_delivery.py and metrics_all.R)
#   tables/{oof_checks, fold_partition_checks, dataset_inventory, pipeline_metric_agreement, coverage,
#           recovery_by_view_by_rep, metrics_by_rep}.csv
suppressPackageStartupMessages({library(data.table); library(here); library(digest)})
source(here::here('src/common/paths.R'))              # SIM_NO_SKLEARN
source(here::here('src/common/theme_simulation.R'))   # method_label, METHOD_LABELS, SCEN_LABS, auroc
setDTthreads(2)
ROOT <- here::here()
OUT <- here::here('data/processed/simulation_multiseed_no_sklearn')
TAB <- file.path(OUT, 'tables')
dir.create(TAB, recursive=TRUE, showWarnings=FALSE)

#' The one file called `name` anywhere below a run folder (stops unless there is exactly one).
find_one <- function(run, name) {
  hits <- list.files(run, pattern=paste0('^', gsub('.', '\\.', name, fixed=TRUE), '$'), recursive=TRUE, full.names=TRUE)
  if (length(hits) != 1) stop(sprintf('%s: expected exactly one %s, found %d', basename(run), name, length(hits)))
  hits
}
#' Repository-relative path (forward slashes), as recorded in the provenance files.
rel <- function(p) {
  stopifnot(startsWith(p, paste0(ROOT, '/')))
  substring(p, nchar(ROOT) + 2)
}
#' List of flat records -> JSON text laid out as Python's json.dumps(records, indent=2).
json_records <- function(recs) {
  str <- function(s) paste0('"', gsub('"', '\\"', gsub('\\', '\\\\', s, fixed=TRUE), fixed=TRUE), '"')
  val <- function(v) if (is.character(v)) str(v) else sprintf('%.0f', v)
  objs <- vapply(recs, function(r)
    paste0('  {\n', paste0('    ', str(names(r)), ': ', vapply(r, val, ''), collapse=',\n'), '\n  }'), '')
  paste0('[\n', paste(objs, collapse=',\n'), '\n]')
}
#' The 144 datasets form the full design grid; seeds run 30001-30144 in order scenario, dt, rho, replicate,
#' and every dataset ID follows <scenario>_n-500_p-3000_dt-<dt>_rho-<rho>_rep-<rep>_gseed-<seed>.
check_design_grid <- function(inv) {
  grid <- expand.grid(rep=1:3, rho=c(0, 0.5, 1), dt=0:3,   # first factor varies fastest
                      scenario=c('S0_linear', 'S1_nonlinear', 'S2_batch', 'S3_noise'), stringsAsFactors=FALSE)
  grid$expected_seed <- 30000L + seq_len(nrow(grid))
  if (nrow(inv) != 144 || anyDuplicated(inv[, .(scenario, dt, rho, rep)]))
    stop('design grid: expected 144 distinct datasets (scenario x dt x rho x replicate), found ', nrow(inv))
  m <- merge(grid, as.data.frame(inv), by=c('scenario', 'dt', 'rho', 'rep'))
  if (nrow(m) != 144 || any(m$expected_seed != m$generation_seed))
    stop('design grid: dataset IDs do not match scenario x dt 0-3 x rho 0/0.5/1 x replicate 1-3 ',
         'with seeds 30001-30144 in that order')
  tag <- vapply(inv$rho, function(r) if (r == round(r)) sprintf('%d', as.integer(r)) else sub('.', 'p', as.character(r), fixed=TRUE), '')
  expected_id <- sprintf('%s_n-500_p-3000_dt-%d_rho-%s_rep-%02d_gseed-%d', inv$scenario, inv$dt, tag, inv$rep, inv$generation_seed)
  bad <- inv$dataset != expected_id
  if (any(bad)) stop('design grid: dataset ID does not follow the naming pattern: ', inv$dataset[which(bad)[1]])
  invisible(TRUE)
}

# Input files, read in place (run folders sorted by name); provenance written before the analysis
runs <- sort(list.dirs(SIM_NO_SKLEARN, recursive=FALSE), method='radix')
inputs <- rbindlist(lapply(runs, function(run) {
  data.table(run=basename(run), kind=c('prediction', 'feature', 'pipeline_metrics'),
             path=vapply(c('all_langs-result.csv', 'all_feature_selection_results.csv', 'metrics.csv'),
                         function(f) find_one(run, f), '', USE.NAMES=FALSE))
}))
provenance <- lapply(seq_len(nrow(inputs)), function(i) with(inputs[i], list(
  run=run, kind=kind, source=rel(path), bytes=file.size(path), sha256=digest::digest(file=path, algo='sha256'))))
writeLines(json_records(provenance), file.path(OUT, 'input_provenance.json'), sep='')

annotate <- function(d) {
  ids <- unique(d$dataset); idx <- match(d$dataset,ids)
  d[, scenario := sub('_n-.*', '', ids)[idx]]
  d[, dt := as.integer(sub('.*_dt-([0-9]+).*', '\\1', ids))[idx]]
  d[, rho := as.numeric(gsub('p', '.', sub('.*_rho-([0-9p]+).*', '\\1', ids)))[idx]]
  d[, rep := as.integer(sub('.*_rep-([0-9]+).*', '\\1', ids))[idx]]
  d[, generation_seed := as.integer(sub('.*_gseed-([0-9]+).*', '\\1', ids))[idx]]
  m <- unique(d$method_raw); d[, method := method_label(m)[match(method_raw,m)]]
  stopifnot(!anyNA(d), all(d$method %in% METHOD_LABELS$label), all(d$scenario %in% names(SCEN_LABS)))
  d
}
pred <- rbindlist(lapply(seq_len(nrow(inputs[kind=='prediction'])), function(i) {
  z <- inputs[kind=='prediction'][i]; d <- fread(z$path); setnames(d, 'method_name', 'method_raw'); d[, run := z$run]; d
}))
pred <- annotate(pred)
stopifnot(all(pred$y %in% 0:1), all(is.finite(pred$phat)))
oof <- pred[, .(n=.N, unique_samples=uniqueN(sample_name), folds=uniqueN(fold), positives=sum(y==1), out_of_unit_interval=sum(phat<0|phat>1)), by=.(dataset,method_raw)]
stopifnot(all(oof$n==500), all(oof$unique_samples==500), all(oof$folds==5), all(oof$positives==250))
labels <- unique(pred[,.(dataset,sample_name,y)])[, .N, by=.(dataset,sample_name)]
stopifnot(all(labels$N==1))
part <- pred[,.(partition=paste(sort(sample_name,method='radix'),collapse=',')), by=.(dataset,method_raw,fold)]
partcheck <- part[,.(distinct_test_sets=uniqueN(partition)),by=dataset]
stopifnot(all(partcheck$distinct_test_sets==5))
fwrite(oof,file.path(TAB,'oof_checks.csv')); fwrite(partcheck,file.path(TAB,'fold_partition_checks.csv'))
keys <- c('dataset','scenario','dt','rho','rep','generation_seed','method_raw','method','run')
perf <- pred[, .(value=auroc(phat,y==1)), by=keys]
perf[, metric:='Prediction']
datasets <- unique(perf[,.(dataset,scenario,dt,rho,rep,generation_seed,run)])
stopifnot(nrow(datasets)==144, uniqueN(datasets$generation_seed)==144,
          all(datasets[, .N, by=.(scenario,dt,rho)]$N==3), all(sort(unique(datasets$rep))==1:3),
          all(sort(unique(datasets$dt))==0:3), all(sort(unique(datasets$rho))==c(0,.5,1)))
check_design_grid(datasets)
fwrite(datasets,file.path(TAB,'dataset_inventory.csv'))
pipe <- rbindlist(lapply(inputs[kind=='pipeline_metrics']$path, fread))
cmp <- merge(perf,pipe,by.x=c('dataset','method_raw'),by.y=c('dataset','method_name'))
cmp[, difference := value-roc_auc]
stopifnot(nrow(cmp)==nrow(perf), all(abs(cmp$difference)<=.000501))
fwrite(cmp[,.(dataset,method_raw,recomputed_auc=value,pipeline_auc=roc_auc,difference)],file.path(TAB,'pipeline_metric_agreement.csv'))
rm(pred); gc()
feat_checks <- list()
for (i in seq_len(nrow(inputs[kind=='feature']))) {
  z <- inputs[kind=='feature'][i]; message('Feature audit: ',z$run)
  f <- fread(z$path, select=c('feature','feature_type','view','coef','method','dataset_name'))
  setnames(f,c('method','dataset_name'),c('method_raw','dataset')); f[,run:=z$run]
  f <- annotate(f)
  stopifnot(all(is.finite(f$coef)), all(f$feature_type %in% c('real','noise')))
  f[, view_raw:=view]; f[,view:=sub('-(ncomp-?[0-9]+|Factor[0-9]+)$','',view)]
  stopifnot(all(f$view %in% paste0('omic',1:3)))
  dup <- f[, .N, by=.(dataset,method_raw,view,feature)]
  stopifnot(all(dup$N==1))
  # Exported feature names encode true/noise; check consistency with the exported truth column.
  stopifnot(all(grepl('_true_',f$feature)==(f$feature_type=='real')))
  rv <- f[, .(value=auroc(abs(coef),feature_type=='real'), n_features=.N,
              n_real=sum(feature_type=='real'), frac_zero=mean(coef==0), view_raw=unique(view_raw)), by=c(keys,'view')]
  stopifnot(all(rv$n_features==3000), all(rv[dt>0]$n_real==300), all(rv[dt==0]$n_real==0))
  feat_checks[[i]] <- rv; rm(f,dup); gc()
}
rv <- rbindlist(feat_checks)
rec <- rv[,.(value=if (.N==3 && all(is.finite(value))) mean(value) else NA_real_, n_views=.N),by=keys]
stopifnot(all(rec$n_views==3), all(is.na(rec[dt==0]$value)), all(is.finite(rec[dt>0]$value)))
rec[,metric:='Recovery']
all <- rbindlist(list(perf,rec),fill=TRUE)
coverage <- all[,.(datasets=uniqueN(dataset), settings=uniqueN(paste(scenario,dt,rho)),rows=.N),by=.(metric,method)]
stopifnot(all(coverage$datasets==144),all(coverage$rows==144),nrow(coverage)==18)
fwrite(coverage,file.path(TAB,'coverage.csv')); fwrite(rv,file.path(TAB,'recovery_by_view_by_rep.csv'))
fwrite(all,file.path(TAB,'metrics_by_rep.csv'))
