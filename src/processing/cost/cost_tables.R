#!/usr/bin/env Rscript
# Cost tables and plot data for Fig 3E and Supplementary Fig S4.
#
# Inputs:  data/processed/computational_cost/tables/cost_by_dataset.csv   (sklearn_trace_cost.py)
#          data/processed/real_prediction/tables/bulk_pooled_metrics.csv
#          data/processed/cost/cost_plot_data.rds                          (process_cost.R, original runs)
#
# Outputs: data/processed/computational_cost/
#            tables/cost_summary.csv    median / IQR task time and median memory per method and stage
#            tables/scaling_fits.csv    log(time) ~ log(n) + log(p) per method (training tasks)
#            tables/task_time_fig3.csv  median training time per method as drawn in Fig 3E
#            cost_plot_data.rds         list(cost, cost_perf, scaling, mm)
#            cost_tree_only.rds         original cost data with the Random Forest / XGBoost training
#                                       times replaced by the sklearn-run values (read by Fig 3 and S4)
suppressPackageStartupMessages({library(here); library(dplyr); library(readr); library(tibble)})
out <- here::here("data/processed/computational_cost")
dir.create(file.path(out, "tables"), recursive = TRUE, showWarnings = FALSE)

cost <- read_csv(file.path(out, "tables/cost_by_dataset.csv"), show_col_types = FALSE)
perf <- read_csv(here::here("data/processed/real_prediction/tables/bulk_pooled_metrics.csv"), show_col_types = FALSE)
cost_perf <- cost %>% filter(stage == "Training") %>%
  inner_join(perf %>% select(method_raw = method_name, dataset, roc_auc, pr_auc), by = c("method_raw", "dataset"))
stopifnot(nrow(cost_perf) == 26 * 11)
summary <- cost %>% group_by(method, method_class, stage) %>%
  summarise(n_datasets = n(), median_time_s = median(time_s), q25_time_s = quantile(time_s, .25),
            q75_time_s = quantile(time_s, .75), median_memory_gib = median(mem_gib), .groups = "drop")
write_csv(summary, file.path(out, "tables/cost_summary.csv"))

# observational scaling exponents with leave-one-dataset-out R2 and a drop-ROSMAP variant
fit_scaling <- function(d) {
  d <- d %>% filter(time_s > 0, n_sub > 0, p_total > 0)
  fit <- lm(log(time_s) ~ log(n_sub) + log(p_total), data = d)
  errors <- sapply(seq_len(nrow(d)), function(i)
    log(d$time_s[i]) - predict(lm(log(time_s) ~ log(n_sub) + log(p_total), data = d[-i, ]), newdata = d[i, ]))
  tibble(alpha_n = unname(coef(fit)[2]), beta_p = unname(coef(fit)[3]), r2 = summary(fit)$r.squared,
         loo_r2 = 1 - sum(errors^2) / sum((log(d$time_s) - mean(log(d$time_s)))^2), n_points = nrow(d))
}
scaling <- cost %>% filter(stage == "Training") %>% group_by(method) %>% group_modify(~{
  all <- fit_scaling(.x); nr <- fit_scaling(filter(.x, dataset != "rosmap"))
  all %>% mutate(alpha_n_no_rosmap = nr$alpha_n, beta_p_no_rosmap = nr$beta_p, loo_r2_no_rosmap = nr$loo_r2)
}) %>% ungroup()
write_csv(scaling, file.path(out, "tables/scaling_fits.csv"))
saveRDS(list(cost = cost, cost_perf = cost_perf, scaling = scaling, mm = unique(cost$dataset)),
        file.path(out, "cost_plot_data.rds"))

# Fig 3E data: original cost data; only the Random Forest / XGBoost training times come from the
# sklearn run (the other methods keep their original task records)
trees <- c("Random Forest", "XGBoost")
co <- readRDS(here::here("data/processed/cost/cost_plot_data.rds"))
orig_cost <- co$cost_perf
co$cost_perf <- bind_rows(orig_cost %>% filter(!method %in% trees), cost_perf %>% filter(method %in% trees))
stopifnot(nrow(co$cost_perf) == nrow(orig_cost), all(trees %in% co$cost_perf$method))
saveRDS(co, file.path(out, "cost_tree_only.rds"))
write_csv(co$cost_perf %>% group_by(method) %>% summarise(median_time_s = median(time_s), .groups = "drop"),
          file.path(out, "tables/task_time_fig3.csv"))
message("[done] cost tables + cost_plot_data.rds + cost_tree_only.rds -> ", out)
