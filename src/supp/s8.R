# Supplementary Fig S8: survival metrics per dataset (RSF and MOFA+; Multiview left out).
# Input: data/processed/survival/survival_plot_data.rds (src/processing/survival/survival_metrics.R)
# Output: results/figures/supp/S8.pdf
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr); library(ggplot2); library(here)
})
source(here::here("src/common/theme_messi.R"))
sv <- readRDS(here::here("data/processed/survival/survival_plot_data.rds"))
MINFO <- sv$minfo; per <- sv$per; hr <- sv$hr; MAIN_METHODS <- sv$main_methods; n_ds <- sv$n_ds
LAB  <- setNames(MINFO$method, MINFO$method_name)
MCOL <- setNames(unname(CLASS_COLORS[MINFO$class]), MINFO$method)
MSHP <- setNames(MINFO$shape, MINFO$method)
ds_order <- per %>% filter(method_name == "sksurv-rsf") %>% arrange(c_harrell_mean) %>% pull(ds_lab)
sup <- per %>% filter(method_name != "cooperative_learning") %>%
  mutate(method = factor(method, levels = setdiff(LAB, "Multiview")),
                      ds_lab = factor(ds_lab, levels = ds_order)) %>%
  select(method, ds_lab, `Harrell's C` = c_harrell_mean, `Uno's C` = c_uno_mean,
         `Mean td-AUC` = mean_auc_mean, IPA = ipa_mean, `Risk score = 0 (%)` = frac_lp0) %>%
  pivot_longer(-c(method, ds_lab), names_to = "metric", values_to = "value") %>%
  mutate(metric = factor(metric, levels = c("Harrell's C", "Uno's C", "Mean td-AUC", "IPA", "Risk score = 0 (%)")),
         lab = ifelse(metric == "Risk score = 0 (%)", sprintf("%.0f", 100 * value),
                      ifelse(metric == "IPA", sprintf("%.3f", value + 0), sprintf("%.2f", value))),
         lab = sub("^-(0[.]0+)$", "\\1", lab),
         fillv = case_when(metric == "IPA" ~ 0.5 + value * 5,
                           metric == "Risk score = 0 (%)" ~ NA_real_, TRUE ~ value))
pS <- ggplot(sup, aes(method, ds_lab)) +
  geom_tile(aes(fill = fillv), colour = "white") +
  geom_text(aes(label = lab), size = 2.3) +
  facet_wrap(~metric, nrow = 1) +
  scale_fill_gradient2(low = "#2166AC", mid = "grey97", high = "#B2182B", midpoint = 0.5,
                       limits = c(0.2, 0.8), oob = scales::squish, na.value = "grey90", guide = "none") +
  labs(x = NULL, y = NULL,
       title = sprintf("Survival metrics per dataset (%d MOMIX datasets; n / events)", n_ds)) +
  theme_messi() + theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 40, hjust = 1))
save_figure(pS, here::here("results/figures/supp/S8.pdf"), height = 4.6)
