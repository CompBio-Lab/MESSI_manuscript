# Fig 6 (simulation): prediction and feature-recovery heatmaps, methods x class shift delta per scenario.
# Input: data/processed/simulation_multiseed/tables/overview_rho_average.csv
#   (src/processing/simulation/metrics_all.R; per setting, mean over the three generated replicates,
#   then equal-weight mean over rho).
# Output: results/figures/main/Fig6.pdf
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr)
  library(ggplot2); library(patchwork); library(here)
})
source(here::here("src/common/theme_messi.R"))
source(here::here("src/common/theme_simulation.R"))   # SCEN_LABS, scen_lab
CLASS_COLORS <- c(Early = "#2B6A9F", Intermediate = "#D68A2A", Late = "#3C8C63")  # = theme_messi

MAIN <- here::here("results/figures/main")

ov <- read_csv(here::here("data/processed/simulation_multiseed/tables/overview_rho_average.csv"),
               show_col_types = FALSE)
summ <- ov %>% pivot_wider(id_cols = c(method, scenario, dt), names_from = metric, values_from = mean) %>%
  rename(roc_auc = Prediction, recovery_auroc = Recovery)
stopifnot(nrow(summ) == 208, all(is.na(summ$recovery_auroc[summ$dt == 0])),
          all(is.na(summ$recovery_auroc[summ$method == "MLP"])))

# Rows = methods (method_levels order, labels coloured by class); columns = delta nested in scenario.
# Same diverging scale centred at 0.5 in both panels. Values = metric per setting averaged over the
# three replicates, then averaged over rho (equal weights).
hm_data <- function(d, y) d %>%
  transmute(method = method_factor_y(method), dt = factor(dt),
            scenario = factor(scen_lab(scenario), levels = unname(SCEN_LABS)),
            value = .data[[y]],
            lab = ifelse(is.na(value), "NA", sub("^(-?)0[.]", "\\1.",sprintf("%.2f", value))))
heat_panel <- function(d, title, tag) {
  ggplot(d, aes(dt, method, fill = value)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = lab, colour = !is.na(value) & abs(value - 0.5) > 0.3), size = 6.5 / .pt,   # 6.5 pt floor for dense heatmap cells
              show.legend = FALSE) +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0.5,
                         limits = c(0, 1), na.value = "grey80", name = "AUC (0.5 = chance)",
                         guide = guide_colourbar(barwidth = unit(45, "mm"), barheight = unit(2.4, "mm"),
                                                 title.position = "left", title.vjust = 0.9)) +
    facet_grid(. ~ scenario, scales = "free_x", space = "free_x") +
    scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
    labs(x = expression("Class shift " * delta), y = NULL, title = title, tag = tag) +
    theme_messi() +
    theme(panel.grid = element_blank(), panel.spacing.x = unit(1.5, "mm"),
          axis.text.y = element_text(colour = CLASS_COLORS[method_class(levels(d$method))]))
}
hA <- hm_data(summ, "roc_auc")
hB <- hm_data(filter(summ, dt > 0), "recovery_auroc")
# ---- takeaway callouts: thin dark outlines on the cells ----
CALL_COL <- "grey15"
cell_box <- function(d, methods, dts, scen, x_offset) {
  lv <- levels(d$method)
  expand.grid(method = methods, dt = dts, stringsAsFactors = FALSE) %>%
    mutate(y = match(method, lv), x = dt - x_offset,
           scenario = factor(scen_lab(scen), levels = unname(SCEN_LABS)))
}
box_layer <- function(b, contiguous = FALSE) {
  if (contiguous) b <- b %>% group_by(scenario) %>%
      summarise(xmin = min(x) - .5, xmax = max(x) + .5, ymin = min(y) - .5, ymax = max(y) + .5, .groups = "drop")
  else b <- b %>% mutate(xmin = x - .5, xmax = x + .5, ymin = y - .5, ymax = y + .5)
  geom_rect(data = b, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), inherit.aes = FALSE,
            fill = NA, colour = CALL_COL, linewidth = 0.75)
}
bA1 <- cell_box(hA, c("IntegrAO", "MLP", "XGBoost", "Random Forest"), 3, "S1_nonlinear", -1)  # dt 0..3 -> x 1..4
bA2 <- cell_box(hA, c("DIABLO-F", "DIABLO-N", "RGCCA-F"), 1:3, "S2_batch", -1)
bB1 <- cell_box(hB, c("MOFA+", "DIABLO-F", "RGCCA-F"), 3, "S1_nonlinear", 0)           # dt 1..3 -> x 1..3
pA <- heat_panel(hA, "Prediction (pooled out-of-fold ROC-AUC)", "A") +
  box_layer(bA1) + box_layer(bA2, contiguous = TRUE)
pB <- heat_panel(hB, "Feature recovery (within-view AUROC)", "B") +
  box_layer(bB1)
H6 <- c(A = 4.0, B = 3.95, legend = 0.4)
stopifnot(sum(H6) <= 8.5)
leg6 <- wrap_elements(full = cowplot::get_plot_component(
  pA + theme(legend.position = "bottom"), "guide-box-bottom", return_all = TRUE))
noleg <- theme(legend.position = "none")
fig6 <- (pA + noleg) / (pB + noleg) / leg6 + plot_layout(heights = H6)
save_figure(fig6, file.path(MAIN, "Fig6.pdf"), height = sum(H6))
