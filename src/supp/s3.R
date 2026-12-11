# Supplementary Fig S3 (early-integration baselines and single-modality reference), two PDFs:
#   S3_1  (panel A) raw concatenation vs PCA50 per sklearn classifier, pooled out-of-fold ROC-AUC
#   S3_2  (panels B, C) win rate and per-dataset delta of each multimodal method vs the
#         single-modality logistic regression (ROC-AUC)
# Inputs:  data/processed/pca50_comparison/tables/{bulk_paired_metrics,bulk_auroc_summary}.csv
#            (src/processing/pca50/pca50_comparison.R)
#          data/processed/real_prediction/tables/integration_gain.csv
# Outputs: results/figures/supp/S3_1.pdf, results/figures/supp/S3_2.pdf,
#          results/tables/s3/S3A_statistics.csv (Wilcoxon p, Holm p and win counts per classifier),
#          results/tables/s3/S3A_paired_values.csv
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2); library(here)
})
source(here::here("src/common/benchmark_stats_utils.R"))   # method labels, colours, theme_messi
SUPP <- here::here("results/figures/supp"); dir.create(SUPP, recursive = TRUE, showWarnings = FALSE)
TAB  <- here::here("results/tables/s3"); dir.create(TAB, recursive = TRUE, showWarnings = FALSE)
save_pdf <- function(p, file, width, height)
  ggplot2::ggsave(file.path(SUPP, file), p, width = width, height = height, device = grDevices::cairo_pdf)

# ---- S3_1: raw concatenation vs PCA50 -------------------------------------------------
input <- here::here("data/processed/pca50_comparison/tables")
wide <- read_csv(file.path(input, "bulk_paired_metrics.csv"), show_col_types = FALSE) %>%
  filter(metric == "roc_auc") %>% rename(`Raw concatenation` = Raw)
summ <- read_csv(file.path(input, "bulk_auroc_summary.csv"), show_col_types = FALSE)
n_ds <- n_distinct(wide$dataset)
stopifnot(nrow(wide) == 104, n_ds == 26, all(summ$n == 26), nrow(summ) == 4,
          all(is.finite(wide$`Raw concatenation`)), all(is.finite(wide$PCA50)),
          min(c(wide$`Raw concatenation`, wide$PCA50)) >= .3)

VAR_COL <- setNames(PAIR_COLORS, c("Raw concatenation", "PCA50"))
long <- wide %>% select(classifier, dataset, `Raw concatenation`, PCA50) %>%
  pivot_longer(c(`Raw concatenation`, PCA50), names_to = "variant", values_to = "roc_auc") %>%
  mutate(variant = factor(variant, levels = names(VAR_COL)),
         classifier = factor(classifier, levels = method_levels(unique(classifier))))
lab <- summ %>% mutate(classifier = factor(classifier, levels = levels(long$classifier)),
                       txt = sprintf("median Δ = %+.3f\np = %.2g", median_delta, p))
# the grey lines are drawn in group order; groups are factor levels in byte order (locale-independent)
p1 <- ggplot(long, aes(variant, roc_auc)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_line(aes(group = factor(dataset, levels = sort(unique(dataset), method = "radix"))), colour = "grey80", linewidth = 0.3) +
  geom_boxplot(aes(colour = variant), fill = NA, outlier.shape = NA, width = 0.45, linewidth = 0.45) +
  geom_point(aes(colour = variant), size = 0.9, alpha = 0.8) +
  geom_text(data = lab, aes(x = 1.5, y = 1.06, label = txt), size = 2.5, lineheight = 0.9, inherit.aes = FALSE) +
  facet_wrap(~ classifier, nrow = 1) +
  scale_colour_manual(values = VAR_COL, name = NULL) +
  scale_x_discrete(labels = c("Raw", "PCA50")) +
  scale_y_continuous(limits = c(0.3, 1.12), breaks = seq(0.3, 1, 0.1)) +
  labs(title = "Early-integration baselines: raw concatenation vs PCA50",
       x = NULL, y = sprintf("Pooled ROC-AUC (%d datasets)", n_ds),
       caption = "Lines join the same dataset. Δ = median over datasets of (raw − PCA50); p = paired Wilcoxon signed-rank (unadjusted).") +
  theme_messi() + theme(legend.position = "none",
                        plot.caption = element_text(size = 6.5, hjust = 0, colour = "grey30"))
save_pdf(p1 + labs(tag = "A") + theme(plot.tag = element_text(face = "bold", size = 14)),
         "S3_1.pdf", width = 7, height = 3.6)
write_csv(summ %>% select(classifier, median_delta, p, p_holm, raw_wins, ties, pca50_wins),
          file.path(TAB, "S3A_statistics.csv"))
write_csv(wide, file.path(TAB, "S3A_paired_values.csv"))

# ---- S3_2: multimodal methods vs single-modality logistic regression ------------------
METRICS    <- c("roc_auc", "pr_auc", "f1_score")
METRIC_LAB <- c(roc_auc = "ROC-AUC", pr_auc = "PR-AUC", f1_score = "F1")
REF_LABELS <- c(gain_mean = "vs mean modality", gain = "vs best modality")

gain <- read_csv(here::here("data/processed/real_prediction/tables/integration_gain.csv"),
                 show_col_types = FALSE) %>% filter(main_text)
n_ds <- n_distinct(gain$dataset)

dd <- bind_rows(lapply(METRICS, function(m) {
  gain %>% transmute(method = method_name, method_class, dataset, metric = m,
                     value = .data[[m]],
                     gain_mean = .data[[paste0(m, "_gain_mean")]],
                     gain = .data[[paste0(m, "_gain")]])
})) %>%
  pivot_longer(c(gain_mean, gain), names_to = "ref_type", values_to = "delta") %>%
  mutate(ref_type = factor(REF_LABELS[ref_type], levels = unname(REF_LABELS)),
         method_class = factor(method_class, levels = c("Early", "Intermediate", "Late")))

th <- function(b = 9) theme_messi(b)
REF_COL <- setNames(PAIR_COLORS, unname(REF_LABELS))
ytxt <- function(lv) element_text(colour = CLASS_COLORS[method_class(lv)])

# delta heatmap: dataset x method, facet by reference
plot_delta_heatmap <- function(metric) {
  d <- dd %>% filter(metric == !!metric)
  ord <- d %>% group_by(dataset) %>% summarise(v = mean(value), .groups = "drop") %>%
    arrange(v) %>% pull(dataset)
  mord <- method_levels(unique(d$method))
  lim <- max(abs(d$delta), na.rm = TRUE)
  d %>% mutate(dataset = factor(dataset, levels = ord), method = factor(method, levels = mord)) %>%
    ggplot(aes(method, dataset, fill = delta)) +
    geom_tile(color = "white", linewidth = 0.3) +
    facet_wrap(~ ref_type) +
    scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0,
                         limits = c(-lim, lim)) +
    labs(x = NULL, y = NULL, fill = bquote(Delta ~ .(METRIC_LAB[[metric]])),
         title = sprintf("%s: multimodal − single-modality logistic regression (%d datasets)",
                         METRIC_LAB[[metric]], n_ds),
         subtitle = "red = multimodal method better than the reference; datasets ordered by mean score") +
    th(8) + theme(axis.text.x = element_text(angle = 45, hjust = 1, colour = CLASS_COLORS[method_class(mord)]),
                  legend.position = "right")
}

# win rate per reference
plot_winrate <- function(metric) {
  d <- dd %>% filter(metric == !!metric)
  win <- d %>% group_by(method, method_class, ref_type) %>%
    summarise(wins = sum(delta > 0), n = n(), win_rate = wins / n, .groups = "drop")
  win <- win %>% mutate(method = method_factor_y(method))
  ggplot(win, aes(win_rate, method)) +
    geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey50") +
    geom_line(aes(group = method), color = "grey80") +
    geom_point(aes(colour = ref_type), size = 2.4) +
    geom_text(aes(label = sprintf("%d/%d", wins, n), colour = ref_type,
                  hjust = ifelse(ref_type == "vs mean modality", -0.35, 1.35)), size = 2.3, show.legend = FALSE) +
    scale_colour_manual(values = REF_COL, name = NULL) +
    scale_x_continuous(limits = c(-0.12, 1.12), breaks = seq(0, 1, 0.25)) +
    labs(x = sprintf("Fraction of datasets where the method beats the reference (%s)", METRIC_LAB[[metric]]),
         y = NULL, title = sprintf("%s: win rate vs single modality", METRIC_LAB[[metric]])) +
    th() + theme(axis.text.y = ytxt(levels(win$method)))
}

supp <- cowplot::plot_grid(plot_winrate("roc_auc") + labs(title = "Win rate vs single modality (ROC-AUC)"),
                           plot_delta_heatmap("roc_auc"), ncol = 1, rel_heights = c(1, 1.9),
                           labels = c("B", "C"), label_size = 14, label_fontface = "bold") +
  theme(plot.background = element_rect(fill = "white", colour = NA))
save_pdf(supp, "S3_2.pdf", width = 7, height = 9.5)
message("[done] S3_1.pdf, S3_2.pdf -> ", SUPP)
