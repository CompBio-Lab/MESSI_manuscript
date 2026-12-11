# Supplementary Fig S7 (two files): simulation results per rho, mean +/- sample SD over three replicates.
#   S7_1: prediction (pooled out-of-fold ROC-AUC); S7_2: feature recovery (mean of three within-view AUROCs).
# Input: data/processed/simulation_multiseed/tables/mean_sd_by_fixed_setting.csv
#   (src/processing/simulation/mean_sd_by_setting.R)
# Outputs: results/figures/supp/S7_1.pdf, results/figures/supp/S7_2.pdf
suppressPackageStartupMessages({library(here); library(dplyr); library(tidyr); library(readr); library(ggplot2)})
source(here::here("src/common/theme_messi.R"))
source(here::here("src/common/theme_simulation.R"))
SUPP <- here::here("results/figures/supp")

summary <- read_csv(here::here("data/processed/simulation_multiseed/tables/mean_sd_by_fixed_setting.csv"),
                    show_col_types = FALSE)
perf <- summary %>% filter(metric == "Prediction") %>% rename(roc_auc = mean)
rec <- summary %>% filter(metric == "Recovery", dt > 0) %>% rename(recovery_auroc = mean)
n_phys <- 144L; n_cell <- 48L

# ---- shared encodings: colour = integration class, shape = method ----
LV <- method_levels(unique(perf$method))
MCOL <- setNames(CLASS_COLORS[method_class(LV)], LV)
MSHP <- setNames(c(16, 17, 15, 18, 16, 1, 17, 2, 15, 18, 3, 16, 17)[seq_along(LV)], LV)
fac_m <- function(d) mutate(d, method = factor(method, levels = LV))
fac_s <- function(d) mutate(d, scenario = factor(scen_lab(scenario), levels = unname(SCEN_LABS)))
ref05 <- geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50", linewidth = 0.4)
scale_m <- list(scale_colour_manual(values = MCOL, name = NULL, drop = FALSE),
                scale_shape_manual(values = MSHP, name = NULL, drop = FALSE))
legend_m <- guides(colour = guide_legend(nrow = 3, byrow = TRUE, override.aes = list(size = 2.2, linewidth = 0.6)),
                   shape = guide_legend(nrow = 3, byrow = TRUE))

# Error bars = mean +/- SD; the visible axis stays 0-1 (coord_cartesian keeps full intervals in the data).
line_panel <- function(d, y, ylab, xbreaks = 0:3) {
  ggplot(fac_s(fac_m(d)), aes(dt, .data[[y]], colour = method, shape = method, group = method)) +
    ref05 +
    geom_errorbar(aes(ymin=.data[[y]]-sd, ymax=.data[[y]]+sd), width=.08, linewidth=.25, alpha=.45, na.rm=TRUE, show.legend=FALSE) +
    geom_line(linewidth = 0.45, alpha = 0.85, na.rm = TRUE) +
    geom_point(size = 1.5, na.rm = TRUE) +
    scale_m + legend_m +
    scale_x_continuous(breaks = xbreaks, expand = expansion(add = 0.25)) +
    scale_y_continuous(breaks = seq(0, 1, .25)) + coord_cartesian(ylim=c(0,1)) +
    labs(x = expression("Class shift " * delta), y = ylab) +
    theme_messi()
}

RHO_LAB <- label_bquote(rows = rho == .(rho))
sA <- line_panel(perf, "roc_auc", "ROC-AUC (pooled OOF)") +
 facet_grid(rho ~ scenario, labeller=RHO_LAB) +
 labs(title=bquote(bold("Prediction per " * rho * " (" * .(n_phys) * " datasets, " * .(n_cell) * " scenario cells)")), tag="A")
sB <- line_panel(rec, "recovery_auroc", "Recovery AUROC", xbreaks=1:3) +
 scale_x_continuous(breaks=1:3, limits=c(.75,3.25)) +
 facet_grid(rho ~ scenario, labeller=RHO_LAB) +
 labs(title=expression(bold("Feature recovery per " * rho * " (mean of 3 views)")), tag="B")
save_figure(sA, file.path(SUPP, "S7_1.pdf"), height = 7)
save_figure(sB, file.path(SUPP, "S7_2.pdf"), height = 7)
