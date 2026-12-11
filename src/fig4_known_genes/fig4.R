# ==============================================================================
# fig4.R -- Figure 4: agreement of feature rankings with known disease genes
#   A  known-cancer-gene AUROC across the cancer datasets (one-sided Wilcoxon vs 0.5, BH across methods)
#   B  prediction vs biology: mean pooled out-of-fold ROC-AUC vs mean known-gene AUROC (cancer datasets)
#   C  method x disease heatmap of known-gene AUROC with the within-view feature-permutation null
#   D  top-10% enrichment ratio across the cancer datasets (one-sided Wilcoxon vs 1, BH across methods)
# Inputs (data/processed):
#   biology/tables/known_gene_discrimination_and_null_12methods.csv, biology/tables/cancer_feature_permutation_summary.csv,
#   biology/ranked_genes.rds                      (src/processing/biology/tree_weight_null.R + biology_report.R)
#   real_prediction/tables/pooled_metrics_all.csv  (real-data prediction processing)
#   single_cell/sc_known_gene_discrimination.csv   (src/processing/biology/sc_known_genes.R)
# Output: results/figures/main/Fig4.pdf
# Run: Rscript src/fig4_known_genes/fig4.R
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr); library(ggplot2)
  library(patchwork); library(ggrepel); library(here)
})
source(here::here("src/common/method_labels.R"))
source(here::here("src/common/theme_messi.R"))   # theme_messi, CLASS_COLORS, SIG_COLORS, sig_label, method_factor_y, save_figure

BIO <- here::here("data/processed/biology")
OUT <- here::here("results/figures/main")

BS <- 9                                              # theme_messi base size
TXT <- BS / ggplot2::.pt * 0.85                      # geom_text size matching ~0.85 x base
th <- theme_messi(BS)
# Method names coloured by integration class: the axis text is kept for spacing but made transparent,
# and the names are drawn with one geom_text layer per class (ggtext markdown labels do not render here).
# `d` needs columns `label` and `y` (position, factor or numeric) plus any facet columns.
class_axis <- function(d, size = BS * 0.95 / ggplot2::.pt) {
  d$cls <- method_class(as.character(d$label))
  c(lapply(names(CLASS_COLORS), function(cl) {
      dd <- d[d$cls %in% cl, , drop = FALSE]
      if (!nrow(dd)) return(NULL)
      geom_text(data = dd, aes(x = -Inf, y = y, label = paste0(label, "  ")), colour = CLASS_COLORS[[cl]],
                hjust = 1, size = size, inherit.aes = FALSE)
    }),
    list(theme(axis.text.y = element_text(colour = "transparent"))))
}
sig_scale <- function(aes = c("colour", "fill"), labels = c(significant = "above chance (BH q < 0.05)",
                                                           `not significant` = "not above chance"))
  scale_colour_manual(values = SIG_COLORS, labels = labels, name = NULL, aesthetics = aes, drop = FALSE)

# ------------------------------------------------------------------ inputs
x <- read_csv(file.path(BIO, "tables/known_gene_discrimination_and_null_12methods.csv"), show_col_types = FALSE)
stopifnot(nrow(x) == 310, !anyDuplicated(x[c("method", "dataset")]))
disc <- x %>% mutate(dataset_name = dataset, auc_p = mw_p, method = method_label(method))
N_CANCER <- n_distinct(disc$dataset_name[disc$disease == "cancer"])
FAMILY <- function(m) ifelse(m %in% c("Logistic", "XGBoost", "Random Forest"), "Baseline", "Multimodal integration")

# BH across the 12 methods
cred <- disc %>% filter(disease == "cancer") %>% group_by(method) %>%
  summarise(median_auroc = median(auroc), mean_auroc = mean(auroc),
            p_vs_chance = suppressWarnings(wilcox.test(auroc, mu = 0.5, alternative = "greater")$p.value),
            n_above = sum(auroc > 0.5), n = n(), .groups = "drop") %>%
  mutate(q_vs_chance = p.adjust(p_vs_chance, "BH"), credible = q_vs_chance < 0.05, sig = sig_label(credible),
         family = factor(FAMILY(method), levels = c("Baseline", "Multimodal integration")),
         lab = ifelse(credible, sprintf("q=%.2g *", q_vs_chance), sprintf("q=%.2g", q_vs_chance)))

# ------------------------------------------------------------------ A: known cancer genes
plot_credibility <- function(title) {
  cr <- cred %>% mutate(method = method_factor_y(method))
  dcan <- disc %>% filter(disease == "cancer") %>%
    left_join(cred %>% dplyr::select(method, sig, family), by = "method") %>%
    mutate(method = method_factor_y(method))
  xmax <- max(dcan$auroc, na.rm = TRUE)
  ggplot(dcan, aes(auroc, method)) +
    geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    geom_boxplot(aes(colour = sig), outlier.shape = NA, fill = NA, width = 0.62, linewidth = 0.45) +
    geom_point(aes(colour = sig), size = 1, alpha = 0.55,
               position = position_jitter(height = 0.16, width = 0, seed = 1)) +
    stat_summary(aes(fill = sig), fun = median, geom = "point",
                 shape = 21, size = 2.4, colour = "white", stroke = 0.5) +
    # q values printed just outside the right panel border
    geom_text(data = cr %>% mutate(xlab_pos = xmax + 0.02),
              aes(x = xlab_pos, y = method, label = lab, colour = sig),
              hjust = 0, size = TXT, show.legend = FALSE) +
    # baseline rows separated from integration methods by facet; strip labels blank
    facet_grid(family ~ ., scales = "free_y", space = "free_y") +
    sig_scale() +
    guides(colour = guide_legend(ncol = 1), fill = guide_legend(ncol = 1)) +
    coord_cartesian(xlim = c(min(dcan$auroc, na.rm = TRUE) - 0.01, xmax + 0.01), expand = FALSE, clip = "off") +
    labs(title = title, x = "known-gene AUROC (0.5 = chance)", y = NULL) +
    th + class_axis(distinct(dcan, method, family) %>% mutate(label = as.character(method), y = method)) +
    theme(panel.grid.major.y = element_blank(), strip.text = element_blank(),
               panel.spacing.y = unit(4, "pt"), plot.margin = margin(4, 52, 4, 4))
}
pA <- plot_credibility(title = sprintf("Known cancer genes, %d datasets", N_CANCER))

# ------------------------------------------------------------------ B: prediction vs biology
pm <- read_csv(here::here("data/processed/real_prediction/tables/pooled_metrics_all.csv"), show_col_types = FALSE) %>%
  filter(!str_detect(method_name, "ncomp-1$")) %>%          # DIABLO/RGCCA: ncomp-2 variants (feature files use ncomp 1+2)
  mutate(method = method_label(method_name)) %>% dplyr::select(method, dataset_name = dataset, roc_auc)
stopifnot(!any(duplicated(pm[c("method", "dataset_name")])))
pvb <- disc %>% filter(disease == "cancer") %>% inner_join(pm, by = c("method", "dataset_name"))
stopifnot(n_distinct(pvb$dataset_name) == N_CANCER, n_distinct(pvb$method) == n_distinct(disc$method))
ms <- pvb %>% group_by(method) %>%
  summarise(pred_mean = mean(roc_auc), pred_se = sd(roc_auc) / sqrt(n()),
            bio_mean = mean(auroc), bio_se = sd(auroc) / sqrt(n()), n_ds = n(), .groups = "drop") %>%
  left_join(cred %>% dplyr::select(method, credible, p_vs_chance), by = "method") %>%
  mutate(class = method_class(method))
across_s <- suppressWarnings(cor.test(ms$pred_mean, ms$bio_mean, method = "spearman"))
wd <- pvb %>% group_by(dataset_name) %>%
  summarise(rho = suppressWarnings(cor(roc_auc, auroc, method = "spearman")), .groups = "drop")

# explicit panel limits so labels can be kept inside the border
XL <- c(0.525, 0.680); YL <- c(0.460, 0.578)
# five labels in the bottom-right cluster are placed explicitly, with a leader line
FIXED_LAB <- tibble(method = c("Logistic", "Multiview", "caretMultimodal", "Random Forest", "XGBoost"),
  lx = c(.658, .635, .557, .557, .650), ly = c(.484, .468, .476, .492, .503),
  hjust = c(.5, .5, 0, 0, .5)) %>%
  left_join(ms %>% dplyr::select(method, pred_mean, bio_mean), by = "method") %>%
  mutate(dx = lx - pred_mean, dy = ly - bio_mean)
pB <- ggplot(ms, aes(pred_mean, bio_mean)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_errorbar(aes(ymin = bio_mean - bio_se, ymax = bio_mean + bio_se, colour = class), width = 0, linewidth = 0.3, alpha = 0.5) +
  geom_errorbar(aes(xmin = pred_mean - pred_se, xmax = pred_mean + pred_se, colour = class), width = 0,
                orientation = "y", linewidth = 0.3, alpha = 0.5) +
  geom_point(aes(colour = class, shape = sig_label(credible)), size = 2.5, stroke = 0.9, fill = "white") +
  geom_segment(data = FIXED_LAB, aes(x = pred_mean, y = bio_mean, xend = lx + ifelse(hjust == 0, .020, 0), yend = ly), linewidth = .3, colour = "grey40") +
  geom_text(data = FIXED_LAB, aes(x = pred_mean + dx, y = bio_mean + dy, label = method, hjust = hjust), size = TXT) +
  geom_text_repel(aes(label = ifelse(method %in% FIXED_LAB$method, "", method)), size = TXT, min.segment.length = 0, seed = 3, segment.size = 0.3, segment.colour = "grey40",
                  box.padding = 0.3, point.padding = 0.15, force = 2, max.overlaps = Inf, xlim = XL + c(0.002, -0.002), ylim = YL + c(0.002, -0.004)) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.04, vjust = 1.25, size = 7.5 / .pt,
           label = sprintf("Spearman ρ = %.2f (p = %.2f)\nwithin-dataset median ρ = %.2f",
                           unname(across_s$estimate), across_s$p.value, median(wd$rho, na.rm = TRUE))) +
  scale_colour_manual(values = CLASS_COLORS, name = "Integration") +
  scale_shape_manual(values = c(significant = 16, `not significant` = 21),
                     labels = c(significant = "above chance (panel A)", `not significant` = "not above chance"),
                     name = NULL, drop = FALSE) +
  scale_y_continuous(limits = YL, expand = c(0, 0)) +
  scale_x_continuous(limits = XL, expand = c(0, 0), breaks = c(0.55, 0.60, 0.65)) +
  labs(title = "Prediction vs biology",
       x = "predictive ROC-AUC (mean)", y = "known-gene AUROC (mean)") +
  th + guides(colour = guide_legend(order = 1, nrow = 1, title.position = "left"),
              shape = guide_legend(order = 2, nrow = 1)) +
  theme(legend.box = "vertical", legend.spacing.y = unit(0, "cm"), legend.margin = margin(0, 0, 0, 0))

# ------------------------------------------------------------------ C: method x disease heatmap
# Cancer = median AUROC over the cancer datasets, * = BH-adjusted Wilcoxon q < 0.05 (as in A).
# Other columns are one dataset each: * = permutation-null FDR < 0.05, + = nominal p < 0.05 only.
sc <- read_csv(here::here("data/processed/single_cell/sc_known_gene_discrimination.csv"), show_col_types = FALSE) %>%
  mutate(method = method_label(method)) %>% dplyr::select(method, dataset_name, auroc, p)
stopifnot(all(sc$method %in% METHOD_LABELS$label))
COLS <- c(cancer = "Cancer (COSMIC)", GSE38609 = "Autism (SFARI)", imaging_omics = "DKD (OT)",
          htx_cell_views = "Heart transplant (MSigDB)", covid_multiomics = "COVID multiomics (OT)", covid_organ = "COVID organ (OT)")
# Feature-permutation null: weights permuted within each view, 10,000 draws, BH across the methods in each column.
null_res <- x %>% mutate(method = method_label(method))
null_can <- read_csv(file.path(BIO, "tables/cancer_feature_permutation_summary.csv"), show_col_types = FALSE) %>%
  mutate(method = method_label(method))
heat_tab <- function() {
  canc <- cred %>% left_join(null_can %>% dplyr::select(method, null_mean = mean_null_auroc_over_datasets), by = "method") %>%
    transmute(method, col = "cancer", auroc = median_auroc, null_mean, mark = ifelse(q_vs_chance < 0.05, "*", ""))
  one <- null_res %>% filter(disease != "cancer") %>%
    transmute(method, col = dataset, auroc, p = emp_p, fdr = emp_fdr12, null_mean,
              mark = case_when(emp_fdr12 < 0.05 ~ "*", emp_p < 0.05 ~ "+", TRUE ~ ""))
  # complete the grid: MOGONET was not run on the COVID datasets (needs >= 3 views; they have 2) -> "NA" tile.
  # complete() on byte-ordered factors, so the result does not depend on the session collation
  bind_rows(canc, one) %>%
    mutate(method = factor(method, levels = sort(unique(method), method = "radix")),
           col = factor(col, levels = sort(unique(col), method = "radix"))) %>%
    tidyr::complete(method, col) %>%
    mutate(method = as.character(method), col = as.character(col)) %>%
    mutate(col = factor(COLS[col], levels = COLS),
           lab = ifelse(is.na(auroc), "NA", paste0(sub("^0", "", sprintf("%.2f", auroc)), mark, "\n(", sub("^0", "", sprintf("%.2f", null_mean)), ")")))
}
plot_heat <- function(title) {
  ht <- heat_tab() %>% mutate(method = method_factor_y(method))
  ggplot(ht, aes(col, method, fill = auroc)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = lab, colour = ifelse(is.na(auroc), "na", ifelse(abs(auroc - 0.5) > 0.12, "light", "dark"))),
              size = TXT * 0.90, lineheight = 0.8, show.legend = FALSE) +
    scale_colour_manual(values = c(light = "white", dark = "black", na = "grey40"), guide = "none") +
    scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0.5,
                         limits = c(0.35, 0.65), oob = scales::squish, breaks = c(0.4, 0.5, 0.65),
                         labels = c("0.4", "0.5", "≥ 0.65"), name = "AUROC", na.value = "grey88") +
    scale_x_discrete(position = "top") +
    coord_cartesian(clip = "off") +
    labs(title = title, x = NULL, y = NULL, caption = "* BH-adjusted p < 0.05   + nominal only\n(brackets) mean AUROC under the null\nNA: MOGONET needs ≥ 3 views") +
    th + class_axis(distinct(ht, method) %>% mutate(label = as.character(method), y = method)) +
    theme(panel.grid = element_blank(), axis.text.x.top = element_text(size = BS * 0.8, lineheight = 0.85, angle = 40, hjust = 0, vjust = 0),
          plot.caption = element_text(hjust = 0, size = 7, colour = "grey30"),
          legend.key.width = unit(6, "mm"), legend.key.height = unit(2.5, "mm"),
          legend.title = element_text(vjust = 0.85), plot.margin = margin(4, 34, 4, 4))
}
pC <- plot_heat("Known genes across diseases")

# ------------------------------------------------------------------ D: top-10% enrichment ratio, all cancer datasets
# Per method x cancer dataset: (fraction of known genes ranked in the top 10% of |coef|) / 0.10; 1 = chance.
# Ranks with ties.method = "average".
er <- readRDS(file.path(BIO, "ranked_genes.rds")) %>% mutate(method = method_label(method)) %>%
  filter(dataset_name %in% unique(disc$dataset_name[disc$disease == "cancer"])) %>%
  group_by(method, dataset_name) %>%
  mutate(pct = (rank(-abscoef, ties.method = "average") - 1) / (n() - 1)) %>%
  summarise(n_known = sum(known), top10_share = mean(pct[known] <= 0.1), .groups = "drop") %>%
  mutate(enrichment_ratio = top10_share / 0.10)
er_s <- er %>% group_by(method) %>%
  summarise(median_er = median(enrichment_ratio), mean_er = mean(enrichment_ratio),
            n_above1 = sum(enrichment_ratio > 1), n = n(),
            p_vs_1 = suppressWarnings(wilcox.test(enrichment_ratio, mu = 1, alternative = "greater")$p.value), .groups = "drop") %>%
  # one-sided one-sample Wilcoxon of the 21 ratios vs 1, BH across the 12 methods
  mutate(q_vs_1 = p.adjust(p_vs_1, "BH"), sig = sig_label(q_vs_1 < 0.05),
         lab = ifelse(q_vs_1 < 0.05, sprintf("%.2f  q=%.2g *", median_er, q_vs_1), sprintf("%.2f  q=%.2g", median_er, q_vs_1))) %>%
  left_join(cred %>% dplyr::select(method, family), by = "method")
plot_er <- function() {
  d <- er %>% left_join(er_s %>% dplyr::select(method, sig, family), by = "method") %>%
    mutate(method = method_factor_y(method))
  es <- er_s %>% mutate(method = method_factor_y(method))
  xmax <- max(d$enrichment_ratio)
  ggplot(d, aes(enrichment_ratio, method)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    geom_boxplot(aes(colour = sig), outlier.shape = NA, fill = NA, width = 0.62, linewidth = 0.45) +
    geom_point(aes(colour = sig), size = 1, alpha = 0.55, position = position_jitter(height = 0.16, width = 0, seed = 1)) +
    stat_summary(aes(fill = sig), fun = median, geom = "point", shape = 21, size = 2.4, colour = "white", stroke = 0.5) +
    geom_text(data = es, aes(x = xmax * 1.04 + 0.05, y = method, label = lab, colour = sig),
              hjust = 0, size = TXT, show.legend = FALSE) +
    facet_grid(family ~ ., scales = "free_y", space = "free_y") +
    sig_scale() + guides(colour = "none", fill = "none") +
    scale_x_continuous(breaks = 0:3) +                       # 0.5-steps crowd the narrow panel
    coord_cartesian(xlim = c(-0.1, xmax * 1.02), expand = FALSE, clip = "off") +
    labs(title = "Top-10% enrichment", x = "known-gene share in top 10% / 10%", y = NULL) +
    th + class_axis(distinct(d, method, family) %>% mutate(label = as.character(method), y = method)) +
    theme(panel.grid.major.y = element_blank(), strip.text = element_blank(),
          panel.spacing.y = unit(4, "pt"), plot.margin = margin(4, 78, 4, 4))
}
pD <- plot_er()

# ------------------------------------------------------------------ assemble (2 x 2)
# wrap_elements(): D is not aligned to C's tall rotated column header, so D's panel fills its own cell.
fig4 <- (((pA + labs(tag = "A")) | (pB + labs(tag = "B"))) + plot_layout(widths = c(0.62, 1))) /
  (((pC + labs(tag = "C")) | wrap_elements(full = pD + labs(tag = "D"))) +
     plot_layout(widths = c(1.3, 2.2))) + plot_layout(heights = c(1.15, 1.12))
save_figure(fig4, file.path(OUT, "Fig4.pdf"), width = 7, height = 8.5)
message("[done] ", file.path(OUT, "Fig4.pdf"))
