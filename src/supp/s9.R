# ==============================================================================
# Supplementary Figure S9. Calibration of the pooled out-of-fold predictions (26 bulk datasets,
# 11 methods).
#   A reliability curves pooled across datasets (ten equal-width bins; dataset bins weighted by
#     sample counts); scores clipped to [0, 1] before binning
#   B median Brier score and ECE over datasets (each dataset weighted equally)
# Input: data/processed/real_prediction/benchmark_stats_plot_data.rds (real_prediction_stats.R)
# Output: results/figures/supp/S9.pdf
# ==============================================================================
suppressPackageStartupMessages({library(here);library(dplyr);library(tidyr);library(readr);library(ggplot2);library(patchwork)})
source(here('src/common/benchmark_stats_utils.R'))
theme_bench <- function(base = 9) theme_messi(base)
D <- readRDS(here('data/processed/real_prediction/benchmark_stats_plot_data.rds'))
n_ds <- length(D$mm_datasets)

# ------------------------------------------------------------- A reliability
cal_curve <- D$calibration$curve %>%
  group_by(method_name, bin) %>%
  summarise(p_mean = weighted.mean(p_mean, n), y_rate = weighted.mean(y_rate, n),
            n = sum(n), .groups = "drop") %>%
  mutate(class = method_class(as.character(method_name)),
         method_name = factor(method_name, levels = method_levels(unique(method_name))))
p_cal <- ggplot(cal_curve, aes(p_mean, y_rate)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60") +
  geom_line(aes(color = class), linewidth = 0.5) + geom_point(aes(size = n, color = class), alpha = 0.7) +
  facet_wrap(~ method_name, ncol = 4) +
  scale_color_manual(values = BENCH_CLASS_COLORS, name = NULL) +
  scale_size_continuous(range = c(0.3, 2.2), guide = "none") +
  scale_x_continuous(breaks = c(0, .5, 1)) + scale_y_continuous(breaks = c(0, .5, 1)) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title = "Reliability (pooled across datasets)",
       x = "Mean predicted probability", y = "Observed event rate") +
  theme_bench(8) + theme(legend.position = "bottom", strip.text = element_text(face = "bold", size = 7),
                         panel.grid.major.x = element_line(color = "grey92"))

# ------------------------------------------------------------- B Brier score and ECE
cal_summ <- D$calibration$summary %>%
  group_by(method_name) %>%
  summarise(brier = median(brier, na.rm = TRUE), ece = median(ece, na.rm = TRUE), .groups = "drop") %>%
  pivot_longer(c(brier, ece)) %>%
  mutate(class = method_class(method_name),
         method_name = method_factor_y(method_name),
         name = recode(name, brier = "Brier score (lower = better)", ece = "ECE (lower = better)"))
p_be <- ggplot(cal_summ, aes(value, method_name, fill = class)) +
  geom_col(width = 0.7) +
  facet_wrap(~name, scales = "free_x") +
  scale_fill_manual(values = BENCH_CLASS_COLORS, guide = "none") +
  labs(title = sprintf("Calibration error (median across %d datasets)", n_ds), x = NULL, y = NULL) +
  theme_bench(8) + theme(strip.text = element_text(face = "bold"))

s_cal <- (p_cal + labs(tag = "A") + theme(plot.tag = element_text(face = "bold", size = 14))) /
  (p_be + labs(tag = "B") + theme(plot.tag = element_text(face = "bold", size = 14))) + plot_layout(heights = c(2.4, 1)) +
  plot_annotation(
    caption = "Scores clipped to [0, 1] before calibration. ECE with 10 equal-width bins.",
    theme = theme(plot.caption = element_text(size = 7, hjust = 0, color = "grey30")))
dir.create(here('results/figures/supp'), recursive = TRUE, showWarnings = FALSE)
ggsave(here('results/figures/supp/S9.pdf'), s_cal, width = 7, height = 9, device = grDevices::cairo_pdf)
