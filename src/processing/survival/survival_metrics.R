# Survival metrics for Fig 7 and Supplementary Fig S8.
# Inputs (October Nextflow survival run, data/raw/survival/oct2026_momix/):
#   metrics_summary.csv   per method x dataset, fold mean/sd metrics
#   all_langs-result.csv  per-sample out-of-fold risk score lp, time, status, fold
#
# Methods: RSF (scikit-survival) on concatenated features = Early; MOFA+ factors + Cox = Intermediate.
#
# Outputs: data/processed/survival/{survival_per_dataset,survival_stats,hr_forest,td_auc_mean}.csv
#          data/processed/survival/survival_plot_data.rds (method info, per-dataset metrics, hazard ratios)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr); library(survival); library(here)
})
source(here::here("src/common/method_labels.R"))
source(here::here("src/common/paths.R"))   # SURVIVAL
SV  <- SURVIVAL
TAB <- here::here("data/processed/survival"); dir.create(TAB, recursive = TRUE, showWarnings = FALSE)

# ---- methods: label / integration class / shape (fillable shapes 21-25) ----
KNOWN <- tibble::tribble(
  ~method_name,           ~method,                ~class,          ~shape,
  "sksurv-rsf",           "RSF",                  "Early",         21,
  "mofa",                 "MOFA+ (Cox)",          "Intermediate",  24,
  "cooperative_learning", "Multiview", "Intermediate",  22)
m <- read_csv(file.path(SV, "metrics_summary.csv"), show_col_types = FALSE)
a <- read_csv(file.path(SV, "all_langs-result.csv"), show_col_types = FALSE)
n_ds <- n_distinct(m$dataset)
extra <- setdiff(unique(m$method_name), KNOWN$method_name)
MINFO <- bind_rows(KNOWN, tibble(method_name = extra, method = extra,
                                 class = coalesce(method_class(extra), "Intermediate"),
                                 shape = rep(c(23, 25, 21, 24), length.out = length(extra)))) %>%
  filter(method_name %in% unique(m$method_name))
LAB  <- setNames(MINFO$method, MINFO$method_name)

# ---- degeneracy: fraction of samples whose OOF risk score is exactly 0 (null Cox model) ----
degen <- a %>% group_by(method_name, dataset) %>%
  summarise(frac_lp0 = mean(lp == 0), n_folds_null = sum(tapply(lp, fold, function(x) all(x == 0))),
            .groups = "drop")
ds_lab <- m %>% distinct(dataset, n, n_events) %>%
  mutate(ds = str_to_title(str_remove(dataset, "^momix-")),
         ds = ifelse(ds %in% c("Aml", "Gbm"), toupper(ds), ds),
         ds_lab = sprintf("%s (%d/%d)", ds, n, n_events))
per <- m %>% left_join(degen, by = c("method_name", "dataset")) %>%
  left_join(ds_lab, by = c("dataset", "n", "n_events")) %>%
  mutate(method = LAB[method_name], null_model = frac_lp0 > 0.5)
write_csv(per %>% select(method, dataset, n, n_events, c_harrell_mean, c_harrell_std, c_uno_mean,
                         ipa_mean, ibs_mean, ibs_null_mean, mean_auc_mean, frac_lp0, n_folds_null, null_model),
          file.path(TAB, "survival_per_dataset.csv"))
MAIN_METHODS <- per %>% group_by(method_name) %>% summarise(k = sum(null_model)) %>%
  filter(k < n_ds / 2) %>% pull(method_name)
MAIN_METHODS <- MINFO$method_name[MINFO$method_name %in% MAIN_METHODS]
message("[main methods] ", paste(LAB[MAIN_METHODS], collapse = ", "))

# ---- statistics (over datasets; two-sided exact Wilcoxon signed-rank) ----
wt <- function(x, mu = 0) suppressWarnings(wilcox.test(x, mu = mu, exact = TRUE))$p.value
stats <- bind_rows(lapply(MINFO$method_name, function(mn) {
  d <- per %>% filter(method_name == mn)
  tibble(method = LAB[[mn]], n_datasets = nrow(d),
         mean_C = mean(d$c_harrell_mean), median_C = median(d$c_harrell_mean),
         n_C_gt_05 = sum(d$c_harrell_mean > 0.5), p_C_vs_05_two_sided = wt(d$c_harrell_mean, 0.5),
         p_C_vs_05_one_sided = suppressWarnings(wilcox.test(d$c_harrell_mean, mu = 0.5, alternative = "greater"))$p.value,
         mean_IPA = mean(d$ipa_mean), n_IPA_gt_0 = sum(d$ipa_mean > 0), p_IPA_vs_0_two_sided = wt(d$ipa_mean),
         n_null_model_datasets = sum(d$null_model))
}))
pairs <- bind_rows(lapply(setdiff(MAIN_METHODS, "sksurv-rsf"), function(mn) {
  w <- per %>% filter(method_name %in% c("sksurv-rsf", mn)) %>%
    select(dataset, method_name, c_harrell_mean, ipa_mean) %>%
    pivot_wider(names_from = method_name, values_from = c(c_harrell_mean, ipa_mean))
  cr <- w[["c_harrell_mean_sksurv-rsf"]]; co <- w[[paste0("c_harrell_mean_", mn)]]
  ir <- w[["ipa_mean_sksurv-rsf"]];     io <- w[[paste0("ipa_mean_", mn)]]
  tibble(method = sprintf("RSF - %s, paired", LAB[[mn]]), other = LAB[[mn]], n_datasets = nrow(w),
         mean_C = mean(cr - co), n_C_gt_05 = sum(cr > co),
         p_C_vs_05_two_sided = wilcox.test(cr, co, paired = TRUE)$p.value,
         mean_IPA = mean(ir - io), n_IPA_gt_0 = sum(ir > io),
         p_IPA_vs_0_two_sided = wilcox.test(ir, io, paired = TRUE)$p.value)
}))
stats <- bind_rows(stats, pairs)
write_csv(stats, file.path(TAB, "survival_stats.csv"))
print(as.data.frame(stats %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))))

# ---- hazard ratios: high vs low predicted risk. Median split WITHIN each test fold (risk scores of
#      different fold models are not on one scale), then Cox model on the pooled OOF groups ----
ar <- a %>% group_by(method_name, dataset, fold) %>%
  mutate(risk = ifelse(lp > median(lp), "High risk", "Low risk")) %>% ungroup()
hr <- ar %>% group_by(method_name, dataset) %>% group_modify(~ {
  nh <- sum(.x$risk == "High risk")
  if (nh < 5 || nh > nrow(.x) - 5)
    return(tibble(HR = NA_real_, lo = NA_real_, hi = NA_real_, p_logrank = NA_real_, n_high = nh))
  cx <- coxph(Surv(time, status) ~ I(risk == "High risk"), data = .x)
  ci <- exp(suppressMessages(confint(cx)))
  sd <- survdiff(Surv(time, status) ~ risk, data = .x)
  tibble(HR = exp(coef(cx))[[1]], lo = ci[1, 1], hi = ci[1, 2],
         p_logrank = pchisq(sd$chisq, 1, lower.tail = FALSE), n_high = nh)
}) %>% ungroup() %>% left_join(degen, by = c("method_name", "dataset")) %>%
  mutate(method = LAB[method_name], null_model = frac_lp0 > 0.5) %>% left_join(ds_lab, by = "dataset")
write_csv(hr, file.path(TAB, "hr_forest.csv"))
#print(as.data.frame(hr %>% select(method, dataset, HR, lo, hi, p_logrank, n_high, frac_lp0) %>%
#                      mutate(across(where(is.numeric), ~ signif(.x, 3)))))

# time-dependent AUC per horizon, mean over datasets (Fig 7C)
tauc <- per %>% filter(method_name %in% MAIN_METHODS) %>%
  mutate(method = factor(method, levels = LAB[MAIN_METHODS])) %>%
  select(method, dataset, null_model, matches("^auc_\\d+_mean$")) %>%
  pivot_longer(matches("^auc_\\d+_mean$"), names_to = "h", values_to = "auc") %>%
  mutate(years = as.numeric(str_extract(h, "\\d+")) / 365.25) %>% filter(!is.na(auc))
tauc_m <- tauc %>% group_by(method, years) %>% summarise(auc = mean(auc), n = n(), .groups = "drop")
write_csv(tauc_m, file.path(TAB, "td_auc_mean.csv"))

saveRDS(list(minfo = MINFO, per = per, hr = hr, main_methods = MAIN_METHODS, n_ds = n_ds),
        file.path(TAB, "survival_plot_data.rds"))
