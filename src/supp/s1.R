# ==============================================================================
# Supplementary Figure S1. Bulk benchmark overview.
#   A dataset landscape (subjects x positive proportion, by cohort)
#   B per-method PR-AUC minus prevalence (chance-corrected PR-AUC)
# Inputs: data/processed/real_prediction/benchmark_stats_plot_data.rds (real_prediction_stats.R);
#         data/processed/benchmark_stats/benchmark_stats_plot_data.rds (submitted_benchmark_stats.R),
#         used only for its row order, which fixes the jitter sequence of the points in B.
# Output: results/figures/supp/S1.pdf
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(stringr)
  library(tibble); library(here); library(readr)
})
source(here::here("src/common/benchmark_stats_utils.R"))

D   <- readRDS(here::here("data/processed/real_prediction/benchmark_stats_plot_data.rds"))
ref <- readRDS(here::here("data/processed/benchmark_stats/benchmark_stats_plot_data.rds"))
keys <- function(d) paste(d$dataset, as.character(d$method_name), sep = "|")
a <- ref$pooled7 %>% mutate(method_name = as.character(method_name))
b <- D$pooled7 %>% mutate(method_name = as.character(method_name))
stopifnot(nrow(a) == 286, nrow(b) == 286, !anyDuplicated(keys(a)), setequal(keys(a), keys(b)))
pooled <- b[match(keys(a), keys(b)), ]

COHORT_COL <- c(GEO = "#0072B2", ROSMAP = "#009E73", MOMIX = "#D55E00", TCGA = "#CC79A7", Multimodal = "#555555")
cohort_of <- function(d) dplyr::case_when(
  str_starts(d, "GSE") ~ "GEO", d == "rosmap" ~ "ROSMAP", str_starts(d, "momix") ~ "MOMIX",
  str_starts(d, "tcga") ~ "TCGA", TRUE ~ "Multimodal")  # clinical_omics (prostate), electrical_omics (heart failure), imaging_omics (DKD)

meta <- pooled %>% group_by(dataset) %>%
  summarise(n_subjects = max(n), positive_prop = max(n_pos) / max(n), .groups = "drop") %>%
  mutate(source = factor(cohort_of(dataset), levels = names(COHORT_COL)))
n_ds <- nrow(meta)
pooled <- pooled %>% left_join(meta %>% select(dataset, positive_prop, source), by = "dataset") %>%
  mutate(pr_gain = pr_auc - positive_prop,
         class = method_class(method_name),
         method_y = method_factor_y(method_name))
MLV <- levels(pooled$method_y)

# ----------------------------------------------------- A dataset landscape
pA <- ggplot(meta, aes(n_subjects, positive_prop, colour = source)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_point(size = 2.2, alpha = 0.9) +
  scale_x_log10() + scale_colour_manual(values = COHORT_COL, name = NULL) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(title = sprintf("%d datasets", n_ds), x = "Subjects (log scale)", y = "Positive proportion") +
  guides(colour = guide_legend(nrow = 2)) + theme_messi()

# ----------------------------------------------------- B PR-AUC minus prevalence
pB <- ggplot(pooled, aes(pr_gain, method_y)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_boxplot(aes(fill = class), outlier.shape = NA, width = 0.65, alpha = 0.35, colour = "grey30", linewidth = 0.35) +
  geom_point(aes(colour = class), position = position_jitter(height = 0.15, width = 0, seed = 1), size = 0.6, alpha = 0.7) +
  scale_fill_class() + scale_colour_class() +
  labs(title = "PR-AUC above prevalence", x = "PR-AUC − positive proportion", y = NULL) +
  theme_messi() + theme(axis.text.y = element_text(colour = CLASS_COLORS[method_class(MLV)]),
                        legend.position = "none")
ov <- cowplot::plot_grid(pA, pB, ncol = 2, rel_widths = c(1, 1.2), labels = c("A", "B"),
                         label_size = 14, label_fontface = "bold", hjust = 0, label_x = 0.005) +
  theme(plot.background = element_rect(fill = "white", colour = NA))
save_figure(ov, here::here("results/figures/supp/S1.pdf"), height = 3.6, width = 7)
