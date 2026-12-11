# ==============================================================================
# Supplementary Figure S2. Critical-difference diagrams of dataset-level ranks (26 bulk datasets,
# 11 methods) for ROC-AUC, PR-AUC, MCC and balanced accuracy (Friedman test + Nemenyi CD).
# Statistics tables compare the original predictions ("submitted") with the predictions after
# the Random Forest / XGBoost re-run ("updated").
# Inputs: data/processed/real_prediction/benchmark_stats_plot_data.rds (real_prediction_stats.R),
#         data/processed/benchmark_stats/benchmark_stats_plot_data.rds (submitted_benchmark_stats.R)
# Outputs: results/figures/supp/S2.pdf; results/tables/s2/{friedman_and_CD, mean_rank_changes,
#          all_Nemenyi_pairs_old_new, Nemenyi_decision_changes, CD_groups_old_new}.csv
# ==============================================================================
suppressPackageStartupMessages({library(here);library(dplyr);library(tidyr);library(readr);library(ggplot2);library(patchwork)})
source(here("src/common/benchmark_stats_utils.R"))
tbl <- here("results/tables/s2")
dir.create(tbl,recursive=TRUE,showWarnings=FALSE)
old <- readRDS(here("data/processed/benchmark_stats/benchmark_stats_plot_data.rds"))
new <- readRDS(here("data/processed/real_prediction/benchmark_stats_plot_data.rds"))
metrics <- c(roc_auc="ROC-AUC",pr_auc="PR-AUC",matthews_corrcoef="MCC",balanced_accuracy="Balanced accuracy")
allstats <- list(); ranks <- list(); pairs <- list(); plots <- list(); groups <- list()
theme_set(theme_messi())
for(v in c("submitted","updated")) {
 D <- if(v=="submitted")old else new
 for(m in names(metrics)) {
  f <- friedman_nemenyi(rank_table(D$pooled7,m))
  stopifnot(f$n_blocks==26,f$k==11)
  mr <- f$mean_ranks
  k <- paste(v,m)
  allstats[[k]] <- tibble(version=v,metric=m,n_datasets=f$n_blocks,n_methods=f$k,p=f$p,W=f$kendall_w,CD=f$cd)
  ranks[[k]] <- tibble(version=v,metric=m,method=names(mr),mean_rank=as.numeric(mr))
  cmb <- t(combn(sort(names(mr),method='radix'),2))  # byte order, independent of the session collation
  gap <- abs(mr[cmb[,1]]-mr[cmb[,2]])
  pairs[[k]] <- tibble(version=v,metric=m,method_a=cmb[,1],method_b=cmb[,2],rank_gap=as.numeric(gap),
   CD=f$cd,significant=gap>f$cd,
   p_nemenyi=ptukey(gap/sqrt(f$k*(f$k+1)/(6*f$n_blocks))*sqrt(2),f$k,Inf,lower.tail=FALSE))
  gs <- nemenyi_groups(mr,f$cd)
  groups[[k]] <- bind_rows(lapply(seq_along(gs),function(i)tibble(version=v,metric=m,group=i,methods=paste(gs[[i]],collapse="; "))))
  if(v=="updated")plots[[m]] <- plot_cd_ggplot(mr,f$cd,
    sprintf("%s: dataset-level ranks",metrics[m]),
    sprintf("%d datasets; Friedman p = %.1e, Kendall's W = %.2f",f$n_blocks,f$p,f$kendall_w))
 }
}
s_ds <- wrap_plots(plots,ncol=1)+plot_annotation(tag_levels="A",theme=theme(plot.tag=element_text(face="bold",size=14)))
dir.create(here("results/figures/supp"),recursive=TRUE,showWarnings=FALSE)
ggsave(here("results/figures/supp/S2.pdf"),s_ds,width=7,height=10,device=grDevices::cairo_pdf)

rank_changes <- bind_rows(ranks) %>% pivot_wider(names_from=version,values_from=mean_rank) %>%
 mutate(change=updated-submitted)
pair_changes <- bind_rows(pairs) %>% select(-CD) %>%
 pivot_wider(names_from=version,values_from=c(rank_gap,significant,p_nemenyi)) %>%
 mutate(decision_changed=significant_submitted!=significant_updated,
        change=case_when(significant_submitted & !significant_updated~"no longer significant",
                         !significant_submitted & significant_updated~"newly significant",TRUE~"unchanged"))
write_csv(bind_rows(allstats),file.path(tbl,"friedman_and_CD.csv"))
write_csv(rank_changes,file.path(tbl,"mean_rank_changes.csv"))
write_csv(pair_changes,file.path(tbl,"all_Nemenyi_pairs_old_new.csv"))
write_csv(filter(pair_changes,decision_changed),file.path(tbl,"Nemenyi_decision_changes.csv"))
write_csv(bind_rows(groups),file.path(tbl,"CD_groups_old_new.csv"))
