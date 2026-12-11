# ==============================================================================
# s6.R - Figure S6, single-cell performance of every method variant (mean over the 5 test folds)
# plus single-view Logistic references.
# Inputs:  data/processed/single_cell/{sc_perf_detail_table,sc_fold_metrics_all_variants}.csv
#          (src/processing/single_cell/single_cell_metrics.R)
# Output:  results/figures/supp/S6.pdf
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(ggplot2); library(here)
})
source(here::here("src/common/benchmark_stats_utils.R"))
IN <- here::here("data/processed/single_cell")

SC_DATASETS <- c("covid_multiomics", "covid_organ", "htx_cell_views")
SC_LABELS   <- c(covid_multiomics = "COVID multiomics", covid_organ = "COVID organ",
                 htx_cell_views   = "Heart transplant")
METRIC_LAB <- c(roc_auc = "ROC-AUC", pr_auc = "PR-AUC")

det <- read_csv(file.path(IN, "sc_perf_detail_table.csv"), show_col_types = FALSE)
multi <- read_csv(file.path(IN, "sc_fold_metrics_all_variants.csv"), show_col_types = FALSE) %>%
  filter(dataset %in% SC_DATASETS) %>%
  mutate(row = bench_label(method_name, collapse = FALSE))
single_rows <- unique(det$row[!det$row %in% multi$row])

# Row order (top -> bottom): single-view references, then method variants in method order.
row_lv <- c(rev(sort(single_rows, method = "radix")),
            unique(multi$row)[order(method_order(unique(multi$method_name)), unique(multi$row), method = "radix")])
row_lv <- rev(unique(row_lv))
det <- det %>% mutate(row = factor(row, levels = row_lv),
                      metric = factor(metric, levels = METRIC_LAB),
                      ds = factor(ds, levels = SC_LABELS))

p <- ggplot(det %>% mutate(ds = factor(sub(" ", "\n", as.character(ds)), levels = sub(" ", "\n", SC_LABELS))),
            aes(ds, row, fill = value)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", value)), size = 2.6) +
  facet_wrap(~metric, nrow = 1) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0.5,
                       limits = c(0, 1), name = "Mean over 5 folds", guide = guide_colourbar(barwidth = unit(45, "mm"))) +
  labs(x = NULL, y = NULL, title = "Single-cell performance, all method variants",
       caption = paste0("Mean over the 5 test folds. Top two rows: Logistic regression on one view at a time; ",
                        "'best single view' is chosen post hoc on the test folds\n(optimistic). ",
                        "Heart transplant has 10 cell-type views; the COVID datasets have 2 views.")) +
  theme_messi(8.5) + theme(panel.grid = element_blank(),
                           plot.caption = element_text(hjust = 0, size = 7, colour = "grey30"),
                           plot.caption.position = "plot")
out <- here::here("results/figures/supp/S6.pdf")
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
ggsave(out, p, width = 7, height = 5.6, device = grDevices::cairo_pdf)
message("[done] S6 -> results/figures/supp/S6.pdf")
