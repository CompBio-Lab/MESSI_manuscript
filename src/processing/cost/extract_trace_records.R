#!/usr/bin/env Rscript
# Task-level cost records of the December real-data sklearn run (RF 500 trees, XGBoost 500 rounds), read from
# its Nextflow execution_trace_*.txt with the same parsers (convert_to_seconds, convert_to_mb) that
# process_cost.R applies to the original runs. Input of sklearn_trace_cost.py.
#
# Usage: Rscript src/processing/cost/extract_trace_records.R \
#          [--input data/raw/real/dec2026/sklearn_only/real_data_all_sklearn_only.tar.gz] \
#          [--out data/processed/delivery_audit/trace_task_records.csv]
#
# --input may also be a run directory containing pipeline_info/execution_trace_*.txt.
suppressPackageStartupMessages({library(here); library(dplyr); library(readr); library(stringr)})
source(here::here("src/common/computational_resources_utils.R"))  # convert_to_seconds/_mb
source(here::here("src/common/paths.R"))                          # REAL_DEC_RAW_TAR
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, d = NULL) { i <- which(args == flag); if (length(i) == 1 && i < length(args)) args[i + 1] else d }
input <- get_arg("--input", REAL_DEC_RAW_TAR)
out   <- get_arg("--out", here::here("data/processed/delivery_audit/trace_task_records.csv"))
pat <- "(^|/)pipeline_info/execution_trace_[^/]+\\.txt$"
if (dir.exists(input)) {
  f <- list.files(input, pattern = "^execution_trace_.*\\.txt$", recursive = TRUE, full.names = TRUE)
  f <- f[basename(dirname(f)) == "pipeline_info"]
} else {
  member <- grep(pat, untar(input, list = TRUE), value = TRUE)
  stopifnot("expected one execution trace in the archive" = length(member) == 1)
  td <- tempfile("messi_trace_"); dir.create(td)
  untar(input, files = member, exdir = td)
  f <- file.path(td, member)
}
stopifnot("expected one execution trace" = length(f) == 1, file.exists(f))
run <- basename(dirname(dirname(f)))
d <- suppressWarnings(read_tsv(f, show_col_types = FALSE, col_types = cols(.default = col_character()))) %>%
  transmute(group = if (grepl("real_data", run)) "real" else NA_character_, run = run,
            process, tag, realtime, peak_rss,
            time_s = convert_to_seconds(realtime),
            mem_gib = convert_to_mb(peak_rss) / 1024)
stopifnot(!is.na(d$group))
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
write_csv(d, out)
message(sprintf("%s: %d tasks -> %s", run, nrow(d), out))
