# Supplementary Fig S10: sensitivity of the bulk mean ranks to the dataset collections.
#   A datasets retained per analysis set (TCGA / MOMIX / other), with the symbol used in B and C
#   B mean ranks, all 26 datasets vs the two targeted exclusions (24 datasets)
#   C mean ranks, all 26 datasets vs the two whole-collection exclusions (16 datasets)
# Inputs:  data/processed/cohort_sensitivity/{mean_ranks_all_five_sets,dataset_membership}.csv
#          (src/processing/cohort/cohort_sensitivity.R)
# Output:  results/figures/supp/S10.pdf
suppressPackageStartupMessages({library(here); library(dplyr); library(readr); library(ggplot2); library(cowplot)})
source(here::here("src/common/benchmark_stats_utils.R"))   # method labels, colours, theme_messi
SUPP <- here::here("results/figures/supp"); dir.create(SUPP, recursive = TRUE, showWarnings = FALSE)
input <- here::here("data/processed/cohort_sensitivity")
ranks <- read_csv(file.path(input, "mean_ranks_all_five_sets.csv"), show_col_types = FALSE)
member <- read_csv(file.path(input, "dataset_membership.csv"), show_col_types = FALSE)
sets <- c("all_26", "exclude_MOMIX_pair", "exclude_TCGA_pair", "exclude_MOMIX", "exclude_TCGA")
set_labels <- c("All datasets", "10 TCGA + 8 MOMIX + 6 other", "8 TCGA + 10 MOMIX + 6 other", "10 TCGA + 6 other", "10 MOMIX + 6 other")
# One symbol per retained set, shared by A (row keys) and B/C (dots): all 26 = hollow black circle.
set_shape  <- setNames(c(1, 17, 15, 17, 15), sets)
set_colour <- setNames(c("#000000", PAIR_COLORS, PAIR_COLORS), sets)
set_stroke <- setNames(c(.9, .5, .5, .5, .5), sets)   # .5 = ggplot default for the filled symbols

# ---- A datasets retained ------------------------------------------------------------
comp <- member %>% filter(included) %>% count(analysis_set, collection, name = "n") %>%
  mutate(analysis_set = factor(analysis_set, levels = rev(sets)), collection = factor(collection, levels = c("TCGA", "MOMIX", "Other")))
totals <- comp %>% group_by(analysis_set) %>% summarise(n = sum(n), .groups = "drop")
keyA <- lapply(sets, function(s) geom_point(data = data.frame(n = -.7, analysis_set = factor(s, levels = rev(sets))),
  aes(n, analysis_set), inherit.aes = FALSE, shape = set_shape[[s]], colour = set_colour[[s]], stroke = set_stroke[[s]], size = 1.7))
pA <- ggplot(comp, aes(n, analysis_set, fill = collection)) +
  geom_col(width = .68, position = position_stack(reverse = TRUE)) +
  geom_text(aes(label = n, colour = collection), position = position_stack(vjust = .5, reverse = TRUE), size = 2.4, show.legend = FALSE) +
  geom_text(data = totals, aes(x = n + .6, y = analysis_set, label = paste0("n = ", n)), inherit.aes = FALSE, hjust = 0, size = 2.4) +
  keyA +   # after the bars, so the y order is still set by comp
  scale_fill_manual(values = c(TCGA = "#555555", MOMIX = "#A6A6A6", Other = "#E1E1E1"), name = NULL) +
  scale_colour_manual(values = c(TCGA = "white", MOMIX = "black", Other = "black"), guide = "none") +
  scale_y_discrete(labels = setNames(set_labels, sets)) +
  scale_x_continuous(limits = c(0, 29.3), breaks = c(0, 10, 20, 26), expand = expansion(mult = 0), oob = scales::oob_keep) +
  coord_cartesian(clip = "off") +   # row symbols sit just left of the panel, outside the x range
  labs(title = "Datasets retained", x = "Number of datasets", y = NULL) +
  theme_messi(8) + theme(panel.grid.major.y = element_blank(), legend.margin = margin(0, 0, 0, 0),
    axis.text.y.left = element_text(margin = margin(r = 18)),
    panel.border = element_rect(colour = "grey25", fill = NA, linewidth = .2))   # unclipped .2 = visible width of the clipped .4 border in B/C

# ---- B, C mean ranks ----------------------------------------------------------------
metrics <- c(roc_auc = "ROC-AUC", pr_auc = "PR-AUC", matthews_corrcoef = "MCC", balanced_accuracy = "Balanced accuracy")
methods <- rev(method_levels(unique(ranks$method)))
draw_dots <- function(keep, title, subtitle, labels) {
  d <- ranks %>% filter(analysis_set %in% keep) %>% mutate(analysis_set = factor(analysis_set, levels = keep),
    metric = factor(metric, levels = names(metrics), labels = metrics),
    y = match(method, methods) + c(.2, 0, -.2)[match(analysis_set, keep)])
  stopifnot(nrow(d) == 132)
  d <- d[order(d$analysis_set == keep[1]), ]   # hollow all-26 circles drawn last, on top
  ggplot(d, aes(mean_rank, y, colour = analysis_set, shape = analysis_set)) +
    geom_line(aes(group = factor(method, levels = sort(unique(method), method = "radix"))), orientation = "y", colour = "grey80", linewidth = .3) +  # byte-ordered groups
    geom_point(aes(stroke = analysis_set), size = 1.7) + facet_wrap(~metric, nrow = 1) +
    scale_colour_manual(values = set_colour[keep], labels = labels, name = "Datasets retained") +
    scale_shape_manual(values = set_shape[keep], labels = labels, name = "Datasets retained") +
    scale_discrete_manual("stroke", values = set_stroke[keep], labels = labels, name = "Datasets retained") +
    scale_x_continuous(limits = c(1, 11), breaks = c(1, 3, 5, 7, 9, 11)) +
    scale_y_continuous(breaks = seq_along(methods), labels = methods, limits = c(.5, 11.5), expand = expansion(mult = 0)) +
    labs(title = title, subtitle = subtitle, x = "Mean rank (1 = best)", y = NULL) +
    guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1)) +
    theme_messi(8) + theme(axis.text.y = element_text(size = 7.8, colour = CLASS_COLORS[method_class(methods)]),
      axis.text.x = element_text(size = 6.5), strip.text = element_text(size = 7.2, face = "bold"),
      plot.subtitle = element_text(size = 6.7, colour = "black", lineheight = 1.05),
      panel.spacing.x = unit(1.8, "mm"), legend.text = element_text(size = 7), legend.title = element_text(size = 7.5),
      legend.key.height = unit(3, "mm"), legend.spacing.y = unit(0, "mm"), legend.margin = margin(0, 0, 0, 0))
}
pB <- draw_dots(sets[1:3], "Targeted exclusions: 26 versus 24 datasets",
  "MOMIX 8: omit momix-melanoma + momix-kidney; TCGA 8: omit tcga-skcm + tcga-kirc",
  c("All 26 datasets", "10 TCGA + 8 MOMIX + 6 other (24)", "8 TCGA + 10 MOMIX + 6 other (24)"))
pC <- draw_dots(sets[c(1, 4, 5)], "Whole-collection exclusions: 26 versus 16 datasets", NULL,
  c("All 26 datasets", "10 TCGA + 6 other (16)", "10 MOMIX + 6 other (16)"))
fig <- cowplot::plot_grid(pA, pB, pC, ncol = 1, rel_heights = c(1.65, 3.75, 3.6), labels = c("A", "B", "C"),
                          label_size = 14, label_fontface = "bold", hjust = 0, vjust = 1)
ggplot2::ggsave(file.path(SUPP, "S10.pdf"), fig, width = 7, height = 9, device = grDevices::cairo_pdf)
message("[done] S10.pdf -> ", SUPP)
