# Fig 7: survival extension (discrimination, IPA, time-dependent AUC, risk stratification).
# Input: data/processed/survival/survival_plot_data.rds (src/processing/survival/survival_metrics.R)
# Output: results/figures/main/Fig7.pdf
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr); library(ggplot2); library(patchwork); library(here)
})
source(here::here("src/common/theme_messi.R"))
sv <- readRDS(here::here("data/processed/survival/survival_plot_data.rds"))
MINFO <- sv$minfo; per <- sv$per; hr <- sv$hr; MAIN_METHODS <- sv$main_methods; n_ds <- sv$n_ds
LAB  <- setNames(MINFO$method, MINFO$method_name)
MCOL <- setNames(unname(CLASS_COLORS[MINFO$class]), MINFO$method)
MSHP <- setNames(MINFO$shape, MINFO$method)
ds_order <- per %>% filter(method_name == "sksurv-rsf") %>% arrange(c_harrell_mean) %>% pull(ds_lab)
mk <- function(d) d %>% filter(method_name %in% MAIN_METHODS) %>%
  mutate(method = factor(method, levels = LAB[MAIN_METHODS]),
         ds_lab = factor(ds_lab, levels = ds_order),
         fillkey = ifelse(null_model, "null", as.character(method)))
dodge <- position_dodge(width = 0.6)
scales_m <- list(
  scale_colour_manual(values = MCOL, name = NULL, breaks = unname(LAB[MAIN_METHODS])),
  scale_shape_manual(values = MSHP, name = NULL, breaks = unname(LAB[MAIN_METHODS]),
                     guide = guide_legend(override.aes = list(fill = unname(MCOL[LAB[MAIN_METHODS]]), linetype = 0))),
  scale_fill_manual(values = c(MCOL, null = "white"), breaks = "null",
                    labels = "open symbol = null Cox model in most folds", name = NULL,
                    guide = guide_legend(override.aes = list(shape = 21, colour = "grey30", size = 2.2))))
dot_panel <- function(d, x, xlo, xhi, ref, xlab) {
  ggplot(d, aes(.data[[x]], ds_lab, colour = method, shape = method, fill = fillkey, group = method)) +
    geom_vline(xintercept = ref, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    geom_errorbar(aes(xmin = .data[[xlo]], xmax = .data[[xhi]]), width = 0, linewidth = 0.4,
                  position = dodge, orientation = "y", na.rm = TRUE) +
    geom_point(size = 2, position = dodge, stroke = 0.8, na.rm = TRUE) +
    scales_m + labs(x = xlab, y = NULL) + theme_messi()
}
pm <- mk(per) %>% mutate(c_lo = c_harrell_mean - c_harrell_std, c_hi = c_harrell_mean + c_harrell_std,
                         ipa_lo = ipa_mean - ipa_std, ipa_hi = ipa_mean + ipa_std)
# column header above the dataset labels: numbers in brackets = patients / deaths (events)
ds_header <- function(xmin = -Inf) list(annotation_custom(xmin = xmin, xmax = Inf, grob = grid::textGrob("(patients / deaths)", x = unit(-2, "mm"), y = unit(1, "npc") + unit(2.5, "mm"),
                                                  hjust = 1, vjust = 0,
                                                  gp = grid::gpar(fontsize = 7.5, fontface = "italic", col = "grey25"))),
                  coord_cartesian(clip = "off"))   # panel border = theme_messi default (0.4) as in all main figures
pA <- dot_panel(pm, "c_harrell_mean", "c_lo", "c_hi", 0.5, "Harrell's C (fold mean ± SD)") +
  labs(title = "Discrimination", tag = "A") + ds_header()
pB <- dot_panel(pm, "ipa_mean", "ipa_lo", "ipa_hi", 0, "IPA (fold mean ± SD)") +
  labs(title = "Prediction accuracy (IPA)", tag = "B") +
  theme(axis.text.y = element_blank())

# C: time-dependent AUC per horizon; thin lines = datasets, thick = mean over datasets
tauc <- pm %>% select(method, dataset, null_model, matches("^auc_\\d+_mean$")) %>%
  pivot_longer(matches("^auc_\\d+_mean$"), names_to = "h", values_to = "auc") %>%
  mutate(years = as.numeric(str_extract(h, "\\d+")) / 365.25) %>% filter(!is.na(auc))
tauc_m <- tauc %>% group_by(method, years) %>% summarise(auc = mean(auc), n = n(), .groups = "drop")
pC <- ggplot(tauc, aes(years, auc, colour = method)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_line(aes(group = interaction(method, dataset)), alpha = 0.25, linewidth = 0.3) +
  geom_line(data = tauc_m, linewidth = 1) +
  geom_point(data = tauc_m, aes(shape = method, fill = method), size = 2, stroke = 0.8) +
  scale_colour_manual(values = MCOL, name = NULL) + scale_fill_manual(values = MCOL, name = NULL) +
  scale_shape_manual(values = MSHP, name = NULL) +
  scale_x_continuous(breaks = 1:5) + scale_y_continuous(limits = c(0.4, 0.9)) +
  labs(x = "Horizon (years)", y = "Time-dependent AUC", title = "Time-dependent AUC", tag = "C") + theme_messi()

# D: forest plot, HR high vs low predicted risk with 95% CI, all datasets, log scale
# Tie handling: risk = "High" iff lp > within-fold median. In a fold where every lp = 0 (null Cox
# model) nobody exceeds the median, so the whole fold is "Low risk"; for the null-model datasets the
# HR is then driven by the few non-null folds and is not meaningful -> not estimable (n.e.).
ph <- mk(hr) %>% mutate(ne = null_model, HR = ifelse(ne, NA, HR), lo = ifelse(ne, NA, lo), hi = ifelse(ne, NA, hi))
ne_pts <- ph %>% filter(ne)
HR_LIM <- c(0.4, 6)
stopifnot(all(c(ph$lo, ph$hi) >= HR_LIM[1] & c(ph$lo, ph$hi) <= HR_LIM[2], na.rm = TRUE))
pD <- ggplot(ph, aes(HR, ds_lab, colour = method, shape = method, fill = fillkey, group = method)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.4, position = dodge,
                orientation = "y", na.rm = TRUE) +
  geom_point(size = 2, position = dodge, stroke = 0.8, na.rm = TRUE) +
  geom_point(data = ne_pts, aes(x = 1), position = dodge, size = 2, stroke = 0.8, colour = "grey55", fill = "white") +
  geom_text(data = ne_pts, aes(x = 1, label = "n.e."), position = dodge, hjust = 1.5, size = 7 / .pt,
            colour = "grey40", show.legend = FALSE) +
  scale_x_log10(breaks = c(0.5, 1, 2, 4), limits = HR_LIM, expand = c(0, 0)) + scales_m +
  labs(x = "HR, high vs low predicted risk (95% CI)", y = NULL, title = "Risk stratification", tag = "D") +
  theme_messi() + ds_header(HR_LIM[1])

H7 <- c(top = 4.0, bottom = 3.75, legend = 0.3)    # one shared legend row at the bottom
leg7 <- wrap_elements(full = cowplot::get_plot_component(pA + theme(legend.position = "bottom"),
                                                         "guide-box-bottom", return_all = TRUE))
noleg <- theme(legend.position = "none")
top <- (pA + noleg | pB + noleg) + plot_layout(widths = c(1.35, 1))
bot <- (free(pC + noleg) | pD + noleg) + plot_layout(widths = c(0.85, 1.25))
fig7 <- top / bot / leg7 + plot_layout(heights = unname(H7))
save_figure(fig7, file.path(here::here("results/figures/main/Fig7.pdf")), height = sum(H7))
