# Supplementary Fig S4: computational cost of the 11 bulk methods across 26 multimodal datasets.
#   A time per task, B peak memory (training per CV fold and full-data feature selection),
#   C observed scaling exponents, D training time vs sample size.
# Cost data: the original runs (data/processed/cost/cost_plot_data.rds, process_cost.R), with the
# Random Forest / XGBoost costs and all four sklearn full-data feature-selection costs taken from the
# sklearn run's Nextflow trace (data/processed/computational_cost/cost_plot_data.rds, cost_tables.R).
# Outputs: results/figures/supp/S4.pdf;
#          results/tables/s4/{cost_summary,cost_by_dataset,scaling_fits}.csv
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(stringr)
  library(tibble); library(here); library(patchwork); library(readr)
})
source(here::here("src/common/benchmark_stats_utils.R"))   # labels, colours, theme_messi
SUPP <- here::here("results/figures/supp"); dir.create(SUPP, recursive = TRUE, showWarnings = FALSE)
TAB  <- here::here("results/tables/s4"); dir.create(TAB, recursive = TRUE, showWarnings = FALSE)

# ---- cost data ------------------------------------------------------------------------
old <- readRDS(here::here("data/processed/cost/cost_plot_data.rds"))
new <- readRDS(here::here("data/processed/computational_cost/cost_plot_data.rds"))
trees <- c("Random Forest", "XGBoost")
other_sklearn <- c("Logistic", "MLP")
stopifnot(nrow(filter(old$cost, method %in% c(trees, other_sklearn), stage == "Model selection")) == 0)
D <- old
D$cost <- bind_rows(filter(old$cost, !method %in% trees),
                    filter(new$cost, method %in% trees | (method %in% other_sklearn & stage == "Model selection")))
stopifnot(nrow(D$cost) == 26 * 11 * 2, !anyDuplicated(D$cost[c("method", "dataset", "stage")]))
D$scaling <- bind_rows(filter(old$scaling, !method %in% trees), filter(new$scaling, method %in% trees))
# training times are the ones drawn in Fig 3E
fig3 <- readRDS(here::here("data/processed/computational_cost/cost_tree_only.rds"))$cost_perf
check <- inner_join(D$cost %>% filter(stage == "Training") %>% select(method, dataset, time_s),
                    fig3 %>% select(method, dataset, time_s), by = c("method", "dataset"), suffix = c("_s4", "_fig3"))
stopifnot(nrow(check) == 286, all(check$time_s_s4 == check$time_s_fig3))
write_csv(D$cost %>% group_by(method, stage) %>%
            summarise(n = n(), median_time_s = median(time_s), median_memory_gib = median(mem_gib), .groups = "drop"),
          file.path(TAB, "cost_summary.csv"))
write_csv(D$cost, file.path(TAB, "cost_by_dataset.csv"))
write_csv(D$scaling, file.path(TAB, "scaling_fits.csv"))

# SELECT_FEATURE stage = full-data feature-selection fit -> label "Feature selection"
STAGE_COL <- setNames(PAIR_COLORS, c("Training", "Feature selection"))
cost <- D$cost %>% mutate(method = method_factor_y(method),
                          stage = recode(stage, "Model selection" = "Feature selection"),
                          stage = factor(stage, levels = names(STAGE_COL)))

# ---- A runtime, B memory --------------------------------------------------------------
cost_box <- function(var, xlab, logx = FALSE) {
  p <- ggplot(cost, aes(.data[[var]], method, colour = stage)) +
    geom_boxplot(outlier.shape = NA, position = position_dodge(width = 0.75), width = 0.65, linewidth = 0.35) +
    # vertical jitter only (jitter.width = dodge/category axis here); never move points along the value (x) axis
    geom_point(position = position_jitterdodge(jitter.width = 0.32, jitter.height = 0, dodge.width = 0.75, seed = 1),
               size = 0.5, alpha = 0.45) +
    scale_colour_manual(values = STAGE_COL, name = NULL) +
    labs(x = xlab, y = NULL) + theme_messi() +
    theme(axis.text.y = element_text(colour = CLASS_COLORS[method_class(levels(cost$method))]))
  if (logx) p + scale_x_log10() else p
}
pA <- cost_box("time_s", "Time per task (s, log scale)") +
  scale_x_log10(breaks = c(10, 100, 1000, 10000), labels = scales::label_comma(), limits = c(NA, 10000)) +
  labs(title = "Execution time")
pB <- cost_box("mem_gib", "Peak RSS (GiB, log scale)") +
  scale_x_log10(breaks = c(0.2, 0.5, 1, 2, 5), labels = c("0.2", "0.5", "1", "2", "5")) +
  labs(title = "Peak memory") +
  theme(axis.text.y = element_blank())

# ---- C scaling exponents --------------------------------------------------------------
sc <- D$scaling %>%
  pivot_longer(c(alpha_n, beta_p), names_to = "term", values_to = "exponent") %>%
  mutate(term = recode(term, alpha_n = "subjects (n)", beta_p = "features (p)"),
         term = factor(term, levels = c("subjects (n)", "features (p)")),
         method = method_factor_y(method))
pS <- ggplot(sc, aes(exponent, method, fill = term)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.4) +
  scale_fill_manual(values = setNames(PAIR_COLORS, levels(sc$term)), name = NULL) +
  labs(title = "Observed scaling exponents",
       x = "Slope of log(training time) on log(n), log(p)", y = NULL) +
  theme_messi() +
  theme(axis.text.y = element_text(colour = CLASS_COLORS[method_class(levels(sc$method))]))

# ---- D log-log scaling scatter --------------------------------------------------------
sc_pts <- D$cost %>% filter(stage == "Training", time_s > 0, n_sub > 0, p_total > 0) %>%
  mutate(method = factor(method, levels = method_levels(unique(method))))
pSS <- ggplot(sc_pts, aes(n_sub, time_s, colour = log10(p_total))) +
  geom_point(size = 1.2, alpha = 0.85) +
  facet_wrap(~ method, ncol = 4, scales = "free_y") +
  scale_x_log10() + scale_y_log10() +
  scale_colour_viridis_c(option = "viridis", name = expression(log[10]~"features")) +
  labs(title = "Training time vs sample size",
       x = "Subjects n (log scale)", y = "Training time per fold (s, log)") +
  theme_messi(8)

# ---- assembly (patchwork 1.3.0 + ggplot2 4.0: `&` and plot_annotation(theme=) are broken -> style per panel)
cap <- paste("Times are per task (one CV fold) from the Nextflow trace; median over folds per dataset.",
             "IntegrAO / MOGONET ran on different node types.",
             "Exponents from log(time) ~ log(n) + log(p): descriptive, not algorithmic Big-O.", sep = "
")
# strip labels: wrap at 11 chars; single long words (caretMultimodal) are split at the camel-case
# boundary so the 7-column facet strips do not clip them.
wrap_strip <- function(x) sub("^caretMultimodal$", "caret\nMultimodal", stringr::str_wrap(x, 11))
pSS2 <- pSS + facet_wrap(~ method, nrow = 2, scales = "free_y", labeller = as_labeller(wrap_strip)) + labs(title = "Training time vs sample size", caption = cap) +
  scale_x_log10(breaks = c(30, 300)) +
  theme(plot.caption = element_text(size = 6.5, hjust = 0, colour = "grey30"),
        legend.position = "right", strip.text = element_text(size = 7), strip.clip = "off",
        axis.text = element_text(size = 6))
top <- (pA | (pB + theme(legend.position = "none")))
supp <- top / (pS + theme(legend.position = "right")) / pSS2 +
  plot_layout(heights = c(1.15, 0.8, 0.85)) + plot_annotation(tag_levels = "A")
ggplot2::ggsave(file.path(SUPP, "S4.pdf"), supp, width = 7, height = 8.5, device = grDevices::cairo_pdf)
message("[done] S4.pdf -> ", SUPP)
