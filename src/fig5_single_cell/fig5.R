# ==============================================================================
# fig5.R - Figure 5, single-cell (pseudobulk) benchmark.
#   A  study design (hand-drawn artwork, assets/sc_design_concept.png)
#   B  pooled out-of-fold ROC-AUC heatmap, methods x datasets
#   C  gain over single-view Logistic: bar = vs best view, dot = vs mean view (rows shared with B)
#   D  rank bump chart across the 3 datasets
#   E  single-cell vs bulk mean rank
# Inputs:  data/processed/single_cell/{sc_pooled_metrics,sc_integration_gain,sc_ranks_per_dataset,
#          sc_vs_bulk_rank}.csv (src/processing/single_cell/single_cell_metrics.R)
# Output:  results/figures/main/Fig5.pdf
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2); library(patchwork)
  library(here); library(png); library(grid)
})
source(here::here("src/common/theme_messi.R"))
IN <- here::here("data/processed/single_cell")

# Method names coloured by integration class (y-axis text; levels = bottom -> top).
class_axis_y <- function(lv) theme(axis.text.y = element_text(colour = unname(
  ifelse(is.na(method_class(lv)), "black", CLASS_COLORS[method_class(lv)]))))

SC_DATASETS <- c("covid_multiomics", "covid_organ", "htx_cell_views")
DS_SHORT <- c(covid_multiomics = "COVID\nmultiomics", covid_organ = "COVID\norgan", htx_cell_views = "Heart\ntransplant")

pooled <- read_csv(file.path(IN, "sc_pooled_metrics.csv"), show_col_types = FALSE) %>%
  rename(roc_auc = pooled_roc_auc) %>% mutate(method = method_factor_y(label))
gain <- read_csv(file.path(IN, "sc_integration_gain.csv"), show_col_types = FALSE)
rk <- read_csv(file.path(IN, "sc_ranks_per_dataset.csv"), show_col_types = FALSE)
rk_cmp <- read_csv(file.path(IN, "sc_vs_bulk_rank.csv"), show_col_types = FALSE)
rho <- rk_cmp$spearman_rho[1]
rk_cmp <- rk_cmp %>% select(-spearman_rho, -spearman_rho_without_MOGONET)

# ---- B: pooled ROC-AUC heatmap -------------------------------------------------------
AUC_LOW <- "#2166AC"; AUC_MID <- "#F7F7F7"; AUC_HIGH <- "#B2182B"
hdr <- pooled %>% distinct(dataset, n, n_pos)
hdr_lab <- setNames(sprintf("%s\n%d / %d pos", DS_SHORT[hdr$dataset], hdr$n, hdr$n_pos), hdr$dataset)
lv_m <- levels(pooled$method)
heat <- tidyr::expand_grid(method = factor(lv_m, levels = lv_m), dataset = SC_DATASETS) %>%
  left_join(pooled %>% transmute(method = factor(as.character(method), levels = lv_m), dataset, roc_auc),
            by = c("method", "dataset")) %>%
  mutate(col = factor(hdr_lab[dataset], levels = hdr_lab[SC_DATASETS]),
         lab = ifelse(is.na(roc_auc), "NA", sprintf("%.2f", roc_auc)),
         txt_col = ifelse(!is.na(roc_auc) & abs(roc_auc - 0.5) > 0.3, "white", "black"))
pB <- ggplot(heat, aes(col, method)) +
  geom_tile(aes(fill = roc_auc), colour = "white", linewidth = 0.6) +
  geom_text(aes(label = lab, colour = txt_col), size = 2.9) +
  scale_colour_identity() +
  scale_fill_gradient2(low = AUC_LOW, mid = AUC_MID, high = AUC_HIGH, midpoint = 0.5, limits = c(0, 1),
                       breaks = c(0, 0.5, 1), na.value = "grey92", name = "Pooled ROC-AUC",
                       guide = guide_colourbar(barwidth = unit(30, "mm"), barheight = unit(2.4, "mm"), title.vjust = 0.9,
                                               title.position = "left")) +
  scale_x_discrete(position = "top", expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_messi(9) + class_axis_y(lv_m) +
  theme(panel.grid = element_blank(), axis.ticks = element_blank(),
        axis.text.x.top = element_text(size = 8, lineheight = 0.9, face = "bold"),
        legend.position = "bottom")

# ---- C: diverging bars = gain vs BEST single view; dot = gain vs MEAN single view ------------
REF_LAB <- c(best = "vs best single view (bar)", mean = "vs mean single view (dot)")
gC <- gain %>% mutate(method = factor(label, levels = lv_m),
                      dsl = factor(DS_SHORT[dataset], levels = DS_SHORT))
pC <- ggplot(gC, aes(y = method)) +
  geom_col(aes(x = gain_best, fill = "best"), width = 0.7) +
  geom_vline(xintercept = 0, linetype = REF_LINE$linetype, colour = REF_LINE$colour, linewidth = REF_LINE$linewidth) +
  geom_point(aes(x = gain_mean, colour = "mean"), size = 1.7) +
  facet_wrap(~dsl, nrow = 1) +
  scale_fill_manual(values = c(best = PAIR_COLORS[2]), labels = REF_LAB["best"], name = NULL) +
  scale_colour_manual(values = c(mean = PAIR_COLORS[1]), labels = REF_LAB["mean"], name = NULL) +
  scale_x_continuous(limits = c(-0.68, 0.3), breaks = c(-0.5, -0.25, 0, 0.25), labels = c("-0.5", "", "0", "")) +
  scale_y_discrete(drop = FALSE) +
  labs(x = "ROC-AUC gain over single-view Logistic", y = NULL) +
  theme_messi(9) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid.major.y = element_blank(),
        strip.text = element_text(size = 8, face = "bold", lineheight = 0.9),
        legend.position = "bottom", legend.box = "horizontal",
        legend.margin = margin(0, 0, 0, 0), legend.spacing.x = unit(1, "mm"))

# ---- D: bump chart of ranks across the 3 datasets ----------------------------------------
HL <- c("Logistic", "DIABLO-N", "Random Forest", "XGBoost")
HL_COL <- c(Logistic = "#2B6A9F", `DIABLO-N` = "#D68A2A", `Random Forest` = "#08306B", XGBoost = "#6BAED6")
bump <- rk %>% mutate(x = match(dataset, SC_DATASETS), hl = label %in% HL,
                      grp = ifelse(hl, label, "other"))
# group in byte order (ggplot2 numbers character groups in collation order)
pD <- ggplot(bump, aes(x, rank, group = factor(label, levels = sort(unique(label), method = "radix")))) +
  geom_line(data = filter(bump, !hl), colour = "grey85", linewidth = 0.5) +
  geom_point(data = filter(bump, !hl), colour = "grey80", size = 1.2) +
  geom_line(data = filter(bump, hl), aes(colour = label), linewidth = 0.9) +
  geom_point(data = filter(bump, hl), aes(colour = label), size = 1.9) +
  ggrepel::geom_text_repel(data = filter(bump, hl, x == 3), aes(label = label, colour = label), hjust = 0,
                           nudge_x = 0.12, direction = "y", size = 2.6, segment.size = 0.2, min.segment.length = 0.3,
                           box.padding = 0.08, seed = 1) +
  scale_colour_manual(values = HL_COL, guide = "none") +
  scale_y_reverse(breaks = c(1, 3, 5, 7, 9, 11), expand = expansion(add = 0.7)) +
  coord_cartesian(clip = "off") +
  scale_x_continuous(breaks = 1:3, labels = unname(DS_SHORT),
                     expand = expansion(add = c(0.15, 1.25))) +
  labs(x = NULL, y = "Rank (1 = best)", subtitle = "Tree-model ranks vary across datasets") +
  theme_messi(9) + theme(panel.grid.minor = element_blank(), plot.tag.location = "margin",
                         plot.subtitle = element_text(size = 8, face = "bold", colour = "grey20"))

# ---- E: single-cell vs bulk rank scatter (fixed label positions) ---------------------------
rank_labels <- tibble(label = c("DIABLO-N","Logistic","Random Forest","MLP","IntegrAO","XGBoost","RGCCA-F","Multiview","caretMultimodal","MOGONET","MOFA+"),
 label_x = c(2.6,3.1,6.3,6.1,8.0,4.8,7.2,2.9,5.2,9.6,9.0),
 label_y = c(4.0,2.6,2.8,4.5,4.2,5.9,6.6,7.6,9.2,6.0,10.1)) %>% left_join(rk_cmp, by="label")
pE <- ggplot(rk_cmp, aes(bulk_rank, sc_rank)) +
  geom_abline(slope = 1, intercept = 0, linetype = REF_LINE$linetype, colour = REF_LINE$colour, linewidth = REF_LINE$linewidth) +
  geom_point(aes(colour = class), size = 2) +
  geom_segment(data = rank_labels, aes(xend = label_x, yend = label_y, colour = class), linewidth = .25, show.legend = FALSE) +
  geom_text(data = rank_labels, aes(x = label_x, y = label_y, label = ifelse(label == "MOGONET", "MOGONET*", label), colour = class), size = 2.6, show.legend = FALSE) +
  annotate("text", x = 10.4, y = 1, hjust = 0, vjust = 1, size = 2.9,
           label = sprintf("Spearman ρ = %.2f", rho)) +
  scale_colour_class(guide = "none") +
  scale_y_reverse(limits = c(11, 1), breaks = c(2, 4, 6, 8, 10)) +
  scale_x_reverse(limits = c(10.5, 1), breaks = c(2, 4, 6, 8, 10)) +
  labs(x = "Bulk mean rank (26 datasets)", y = "Single-cell mean rank") +
  theme_messi(9) + theme(plot.tag.location = "margin")

# ---- A: design image, white margin cropped --------------------------------------------------
img <- png::readPNG(here::here("assets/sc_design_concept.png"))
local({
  g <- if (length(dim(img)) == 3) rowMeans(img[, , 1:3, drop = FALSE], dims = 2) else img
  ink <- if (length(dim(img)) == 3 && dim(img)[3] == 4) img[, , 4] > 0.1 & g < 0.95 else g < 0.95
  r <- range(which(rowSums(ink) > 0)); c <- range(which(colSums(ink) > 0)); pad <- 20
  r <- c(max(1, r[1] - pad), min(nrow(ink), r[2] + pad)); c <- c(max(1, c[1] - pad), min(ncol(ink), c[2] + pad))
  img <<- img[r[1]:r[2], c[1]:c[2], , drop = FALSE]
})
pA <- wrap_elements(full = rasterGrob(img, interpolate = TRUE)) + theme(plot.margin = margin(2, 2, 2, 2))

# ---- layout: 7 in wide, 8.5 in tall ----------------------------------------------------------
W <- MAIN_WIDTH_IN; H <- 8.5
hA <- 2.85; hBC <- 3.45; hDE <- 2.2          # printed row heights (in)
wB <- 0.42; wD <- 0.5
tt <- theme(plot.tag = element_text(face = "bold", size = 14))
tag <- function(p, t) p + labs(tag = t) + tt
# B + C share one legend row under them; E's x-axis title is freed from D's two-line labels.
rowBC <- wrap_elements(full = (tag(pB, "B") + tag(pC, "C") +
                               plot_layout(widths = c(wB, 1 - wB), guides = "collect") +
                               plot_annotation(theme = theme(legend.position = "bottom", legend.box = "horizontal",
                                 legend.margin = margin(0, 6, 0, 6), legend.box.spacing = unit(1, "mm")))))
rowDE <- wrap_elements(full = tag(pD, "D") + free(tag(pE, "E"), type = "label", side = "b") +
                         plot_layout(widths = c(wD, 1 - wD)))
fig <- tag(pA, "A") / rowBC / rowDE +
  plot_layout(heights = c(hA, hBC, hDE))
save_figure(fig, here::here("results/figures/main/Fig5.pdf"), height = H, width = W)
message("[done] Fig5 -> results/figures/main/Fig5.pdf")
