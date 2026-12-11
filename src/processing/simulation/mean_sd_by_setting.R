# Mean and sample SD over the three generated replicates at each fixed scenario / delta / rho.
# Input:  data/processed/simulation_multiseed/tables/metrics_by_rep.csv (metrics_all.R)
# Output: data/processed/simulation_multiseed/tables/mean_sd_by_fixed_setting.csv (read by S7 and S11)
suppressPackageStartupMessages({library(here); library(dplyr); library(readr)})
TAB <- here::here("data/processed/simulation_multiseed/tables")
raw <- read_csv(file.path(TAB, "metrics_by_rep.csv"), show_col_types = FALSE)
summary <- raw %>% group_by(metric, method, scenario, dt, rho) %>%
  summarise(mean = mean(value), sd = sd(value), n_rep = n(), .groups = "drop")
stopifnot(all(summary$n_rep == 3), n_distinct(raw$dataset) == 144,
          !anyDuplicated(raw[c("metric", "method", "scenario", "dt", "rho", "rep")]))
write_csv(summary, file.path(TAB, "mean_sd_by_fixed_setting.csv"))
