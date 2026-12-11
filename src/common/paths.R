# paths.R - every raw-data location, defined once (relative to the repository root via here::here()).
# Python twin: src/common/paths.py (keep the two in step).
#
# data/raw/
#   real/oct2026/{bulk,multimodal,covid_only,htx_only}/   October 2026: the original pipeline runs (all methods).
#       all_feature_selection_results.csv, all_langs-result.csv, execution_trace.txt, metrics.csv,
#       parsed_metadata.csv (flattened from the old copied_results_* run folders)
#   real/dec2026/sklearn_only/                            December 2026: scikit-learn re-run on the real data,
#       real_data_all_sklearn_only.tar.gz                 RF/XGBoost re-run (500 trees/rounds), Logistic/MLP
#                                                         full-data tasks (feature weights, cost)
#       real_data_all_sklearn_only_pca.tar.gz             PCA50 variant of the four scikit-learn methods
#   simulation/dec2026/{no_sklearn,sklearn_only}/<run>/   December 2026: 144 simulated datasets (48 settings x 3 replicates)
#       (Nextflow run folders; non-scikit-learn methods and scikit-learn methods)
#   survival/oct2026_momix/                               October 2026: survival run (MOMIX datasets)
#   reference_known_gene_sets/                            known disease-gene sets (NCG, Open Targets, SFARI)
#

RAW_DIR       <- here::here("data/raw")
PROCESSED_DIR <- here::here("data/processed")
RESULTS_DIR   <- here::here("results")

REAL_OCT             <- file.path(RAW_DIR, "real", "oct2026")
REAL_OCT_COLLECTIONS <- c("bulk", "multimodal", "covid_only", "htx_only")
#' Folder of one (or more) October collections, or a file inside it, e.g. real_oct("bulk", "metrics.csv").
real_oct <- function(collection, file = NULL) {
  stopifnot("unknown October collection" = all(collection %in% REAL_OCT_COLLECTIONS))
  d <- file.path(REAL_OCT, collection)
  if (is.null(file)) d else file.path(d, file)
}

REAL_DEC         <- file.path(RAW_DIR, "real", "dec2026", "sklearn_only")
REAL_DEC_RAW_TAR <- file.path(REAL_DEC, "real_data_all_sklearn_only.tar.gz")
REAL_DEC_PCA_TAR <- file.path(REAL_DEC, "real_data_all_sklearn_only_pca.tar.gz")

SIM_NO_SKLEARN <- file.path(RAW_DIR, "simulation", "dec2026", "no_sklearn")
SIM_SKLEARN    <- file.path(RAW_DIR, "simulation", "dec2026", "sklearn_only")

SURVIVAL        <- file.path(RAW_DIR, "survival", "oct2026_momix")
KNOWN_GENE_SETS <- file.path(RAW_DIR, "reference_known_gene_sets")
