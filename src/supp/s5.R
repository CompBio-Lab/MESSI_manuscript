# ==============================================================================
# s5.R -- Supplementary Fig S5: known-gene AUROC per method and dataset (21 cancer datasets, autism, DKD)
# * = feature-permutation-null FDR < 0.05 (BH across the 12 methods within each dataset).
# Input:  data/processed/biology/tables/known_gene_discrimination_and_null_12methods.csv
#         (src/processing/biology/biology_report.R)
# Output: results/figures/supp/S5.pdf
# Run: Rscript src/supp/s5.R
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(ggplot2); library(here)
})
source(here::here("src/common/method_labels.R"))
source(here::here("src/common/theme_messi.R"))   # theme_messi, CLASS_COLORS, method_factor_y, save_figure

OUT <- here::here("results/figures/supp")
BS <- 9                                              # theme_messi base size
th <- theme_messi(BS)
# Method names coloured by integration class: the axis text is kept for spacing but made transparent,
# and the names are drawn with one geom_text layer per class (ggtext markdown labels do not render here).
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
supp_cap <- function(x) theme(plot.caption = element_text(hjust = 0, size = 7, colour = "grey30"))

x <- read_csv(here::here("data/processed/biology/tables/known_gene_discrimination_and_null_12methods.csv"), show_col_types = FALSE)
disc <- x %>% select(-emp_fdr12) %>% mutate(method = method_label(method), dataset_name = dataset)
null_res <- x %>% mutate(method = method_label(method))

hm <- disc %>% filter(disease %in% c("cancer", "autism", "DKD")) %>%
  left_join(null_res %>% dplyr::select(method, dataset_name = dataset, emp_fdr12), by = c("method", "dataset_name")) %>%
  mutate(star = ifelse(emp_fdr12 < 0.05, "*", ""),
         dgroup = factor(ifelse(disease == "cancer", "Cancer (COSMIC CGC)", "Other"), levels = c("Cancer (COSMIC CGC)", "Other")),
         dataset_lab = case_when(dataset_name == "GSE38609" ~ "GSE38609 (autism)",
                                 dataset_name == "imaging_omics" ~ "imaging_omics (DKD)", TRUE ~ dataset_name))
stopifnot(nrow(hm) == 276, n_distinct(hm$dataset_name) == 23, n_distinct(hm$method) == 12, !anyNA(hm$emp_fdr12))
# columns ordered by mean AUROC across methods
ds_ord <- hm %>% group_by(dataset_lab) %>% summarise(m = mean(auroc), .groups = "drop") %>% arrange(desc(m)) %>% pull(dataset_lab)
pS5 <- hm %>% mutate(method = method_factor_y(method), dataset_lab = factor(dataset_lab, levels = ds_ord)) %>%
  ggplot(aes(dataset_lab, method, fill = auroc)) +
  geom_tile(colour = "white") + geom_text(aes(label = star), size = 3.4, vjust = 0.78) +
  facet_grid(. ~ dgroup, scales = "free_x", space = "free_x") +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0.5, name = "AUROC") +
  labs(title = "Known-gene AUROC per dataset", x = NULL, y = NULL,
       caption = paste0("* = permutation-null FDR < 0.05 (BH across methods within dataset).\n",
                        "Tied importance scores vary by method and dataset; interpret stars alongside AUROC.")) +
  coord_cartesian(clip = "off") +
  th + supp_cap() + class_axis(tibble(label = unique(hm$method), y = label,
                                      dgroup = factor(levels(hm$dgroup)[1], levels = levels(hm$dgroup)))) +
  theme(axis.text.x = element_text(angle = 50, hjust = 1, size = 7), panel.grid = element_blank(),
                          legend.position = "right")
save_figure(pS5, file.path(OUT, "S5.pdf"), width = 7, height = 4.4)
message("[done] ", file.path(OUT, "S5.pdf"))
