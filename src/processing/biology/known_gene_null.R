# ==============================================================================
# known_gene_null.R -- gene rankings of all methods and the feature-permutation null of the
# known-gene AUROC (Fig 4, Supp Fig S5).
#
# Gene scores: max |coef| over a gene's feature rows and components (as in known_genes_bulk.R and
# known_genes_single_cell.R), on the feature tables with the sklearn weights of the sklearn-only run
# (stage_feature_weights.py). Methods other than Random Forest and XGBoost keep their original weights;
# their AUROCs and Mann-Whitney p values must reproduce known_genes_bulk.R / known_genes_single_cell.R.
#
# Null: within each method x dataset, permute feature weights among features WITHIN each view, moving
# a feature's weights across components together as one row. The feature->gene map and the known-gene
# labels stay fixed. Gene scores are rebuilt (max |coef|) and the AUROC is recomputed (mid-ranks).
#   empirical p = (1 + #{null AUROC >= observed}) / (1 + B), B = 10,000
# Seeds: 20261104 + index of the method x dataset pair in the list sorted by dataset and method; views
# are permuted in case-insensitive alphabetical order. Random Forest and XGBoost (re-run with the
# sklearn-only weights) are indexed within their own list and use byte order for the views.
# Sensitivity (non-cancer datasets, B = 2,000; seed offsets 100000 and 200000): pool = all features of
# the view, including those that do not map to a gene; and pool = all scored features of the dataset.
# BH: main family = all methods except Random Forest and XGBoost (mw_fdr, emp_fdr); all methods
# (mw_fdr12, emp_fdr12).
#
# Inputs:  data/processed/biology/feature_weights/{bulk,multimodal,cov_feat,htx_feat}.csv
#          data/raw/reference_known_gene_sets/ and msigdbr
#          data/processed/biology_validation/known_gene_discrimination.csv, data/processed/single_cell/sc_known_gene_discrimination.csv
# Outputs: data/processed/biology/ranked_genes.rds                  (gene scores, all methods)
#          data/processed/biology/null/null_results.csv             (per method x dataset)
#          data/processed/biology/null/null_cancer_summary.csv      (per method, 21 cancer datasets)
# Cache:   data/cache/known_gene_null/<key>/ holds a copy of the three outputs. The key is a hash of the inputs
#          above, the msigdbr version and the null settings (NULL_VERSION, seed, B, tolerance). If the cache
#          has the outputs for the current key, they are copied back and nothing is recomputed.
#          Set MESSI_NO_CACHE=1 to recompute anyway; increase NULL_VERSION when the computation changes.
# Run:     Rscript src/processing/biology/known_gene_null.R   (about 7-10 minutes on 12 workers; seconds when cached)
# ==============================================================================
ROOT <- here::here()
source(file.path(ROOT, "src/common/paths.R"))   # KNOWN_GENE_SETS
STAGE <- file.path(ROOT, "data/processed/biology/feature_weights")
BIO <- file.path(ROOT, "data/processed/biology")
OUT <- file.path(BIO, "null")
SEED <- 20261104L
B_NONCANCER <- 10000L
B_CANCER    <- B_NONCANCER
B_SENS      <- 2000L      # sensitivity runs
NCORES      <- 12L
TOL         <- 1e-10     # ">=" on AUROC uses this tolerance (floating-point sums of mid-ranks)
TREES       <- c("sklearn-random_forest", "sklearn-xgboost")       # methods with updated weights; not in the main BH family

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(stringr); library(parallel)
})
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
T0 <- Sys.time()
msg <- function(...) cat(sprintf("[%6.1f min] ", as.numeric(difftime(Sys.time(), T0, units = "mins"))), ..., "\n", sep = "")

# ------------------------------------------------------------------ cache
NULL_VERSION <- 1L
CACHE_INPUTS <- c(
  file.path(STAGE, c("bulk.csv", "multimodal.csv", "cov_feat.csv", "htx_feat.csv")),
  file.path(KNOWN_GENE_SETS, c("NCG_cancerdrivers_annotation_supporting_evidence.tsv",
                               "OT-MONDO_0005016-DKD-associated-targets-10_2_2026-v26_09.tsv", "sfari_autism.csv")),
  Sys.glob(file.path(KNOWN_GENE_SETS, "OT-MONDO_0100096-COVID19-*.tsv"))[1],
  file.path(ROOT, "data/processed/biology_validation/known_gene_discrimination.csv"),
  file.path(ROOT, "data/processed/single_cell/sc_known_gene_discrimination.csv"))
CACHE_OUTPUTS <- c(file.path(BIO, "ranked_genes.rds"),
                   file.path(OUT, c("null_results.csv", "null_cancer_summary.csv")))
stopifnot("an input of the null is missing" = all(file.exists(CACHE_INPUTS)))
cache_key <- digest::digest(c(
  unname(vapply(CACHE_INPUTS, digest::digest, "", algo = "sha256", file = TRUE)),
  as.character(packageVersion("msigdbr")),
  paste(NULL_VERSION, SEED, B_NONCANCER, B_CANCER, B_SENS, TOL, paste(TREES, collapse = ","))), algo = "sha256")
CACHE <- file.path(ROOT, "data/cache/known_gene_null", substr(cache_key, 1, 16))
if (!identical(Sys.getenv("MESSI_NO_CACHE"), "1") && all(file.exists(file.path(CACHE, basename(CACHE_OUTPUTS))))) {
  stopifnot(file.copy(file.path(CACHE, basename(CACHE_OUTPUTS)), CACHE_OUTPUTS, overwrite = TRUE, copy.date = TRUE))
  msg("cache hit (", basename(CACHE), "): restored ", paste(basename(CACHE_OUTPUTS), collapse = ", "),
      "; set MESSI_NO_CACHE=1 to recompute")
  quit(save = "no", status = 0)
}
msg("cache miss (", basename(CACHE), "): computing the permutation null")

# ------------------------------------------------------------------ gene sets
CANCER_DS <- c("tcga-acc","tcga-blca","tcga-brca","tcga-esca","tcga-kich","tcga-kirc","tcga-meso","tcga-skcm",
               "tcga-stes","tcga-thca","momix-aml","momix-breast","momix-colon","momix-gbm","momix-kidney",
               "momix-liver","momix-lung","momix-melanoma","momix-ovarian","momix-sarcoma","clinical_omics")
DS_SET <- c(setNames(rep("cancer", length(CANCER_DS)), CANCER_DS), imaging_omics = "DKD", GSE38609 = "autism",
            covid_multiomics = "covid", covid_organ = "covid", htx_cell_views = "rejection")
GENE_VIEWS <- c("RNAseq_HiSeq_Gene_level", "exp", "rna", "mrna", "genomics")

G  <- KNOWN_GENE_SETS
up <- function(x) toupper(unique(x[!is.na(x) & x != ""]))
rd <- function(f, ...) as.data.frame(suppressMessages(readr::read_delim(f, show_col_types = FALSE, ...)))
ncg   <- rd(file.path(G, "NCG_cancerdrivers_annotation_supporting_evidence.tsv"), delim = "\t")
dkd   <- rd(file.path(G, "OT-MONDO_0005016-DKD-associated-targets-10_2_2026-v26_09.tsv"), delim = "\t")
sfari <- rd(file.path(G, "sfari_autism.csv"), delim = ",")
covid <- rd(Sys.glob(file.path(G, "OT-MONDO_0100096-COVID19-*.tsv"))[1], delim = "\t")
REJ   <- up(msigdbr::msigdbr(species = "Homo sapiens", collection = "H") %>%
              filter(gs_name == "HALLMARK_ALLOGRAFT_REJECTION") %>% pull(gene_symbol))
GENE_SETS <- list(cancer = up(ncg$symbol[!is.na(ncg$cgc_annotation) & ncg$cgc_annotation != ""]),
                  DKD = up(dkd$symbol[dkd$globalScore >= 0.1]), autism = up(sfari$`gene-symbol`),
                  covid = up(covid$symbol[covid$globalScore >= 0.1]), rejection = REJ)
msg("gene-set sizes: ", paste(names(GENE_SETS), lengths(GENE_SETS), sep = "=", collapse = ", "))

# ------------------------------------------------------------------ feature tables, parsed as in known_genes_bulk.R
cols <- c("feature", "view", "coef", "method", "dataset_name")
bulk <- rbindlist(lapply(file.path(STAGE, c("bulk.csv", "multimodal.csv")), fread, select = cols, showProgress = FALSE))
bulk <- bulk[dataset_name %in% names(DS_SET)]
bulk[, base_view := str_remove(view, "-(ncomp-\\d+|Factor\\d+)$")]
bulk <- bulk[base_view %in% GENE_VIEWS]
bulk[, raw := str_remove(str_remove(feature, paste0("^", base_view, "_")), "\\|\\d+$")]
dot_fmt <- bulk[!str_detect(raw, "^(ENSG|ILMN_)"), .(f = mean(str_detect(raw, "\\.\\d+$"))), by = dataset_name][f > 0.9, dataset_name]
msg("'.ENTREZ' format: ", paste(dot_fmt, collapse = ", "))
bulk[, raw := ifelse(dataset_name %in% dot_fmt, str_remove(raw, "\\.\\d+$"), raw)]
bulk[, raw := ifelse(str_detect(raw, "^(ENSG|ILMN_)"), raw, str_replace_all(raw, "\\.", "-"))]
suppressPackageStartupMessages({library(AnnotationDbi); library(org.Hs.eg.db); library(illuminaHumanv4.db)})
map_symbol <- function(raw) {
  raw <- as.character(raw); out <- toupper(raw)
  ilmn <- str_detect(raw, "^ILMN_"); ens <- str_detect(raw, "^ENSG")
  if (any(ilmn)) { m <- suppressMessages(AnnotationDbi::mapIds(illuminaHumanv4.db, keys = raw[ilmn], column = "SYMBOL", keytype = "PROBEID", multiVals = "first")); out[ilmn] <- toupper(unname(m)) }
  if (any(ens))  { m <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db, keys = str_remove(raw[ens], "\\.\\d+$"), column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")); out[ens] <- toupper(unname(m)) }
  out
}
bulk[, gene := map_symbol(raw)]
bulk[, scored := !is.na(gene) & gene != "" & !str_detect(gene, "^LOC|^HSA-|^\\d+$")]
bulk <- bulk[, .(method, dataset = dataset_name, view = base_view, feature, gene, scored, view_full = view, coef)]

# ------------------------------------------------------------------ single-cell feature tables, parsed as in known_genes_single_cell.R
sc <- rbindlist(lapply(file.path(STAGE, c("cov_feat.csv", "htx_feat.csv")), fread, select = cols, showProgress = FALSE))
sc <- sc[dataset_name %in% names(DS_SET)]
sc[, base_view := str_remove(view, "-(Factor\\d+|ncomp-\\d+)$")]
sc[, pfx := str_match(feature, "^(RNA|Protein)_")[, 2]]
sc[, src_view := ifelse(dataset_name != "htx_cell_views" & !is.na(pfx), pfx, base_view)]
sc[, modality := fcase(dataset_name == "covid_multiomics" & src_view == "RNA", "PBMC mRNA",
                       dataset_name == "covid_multiomics" & src_view == "Protein", "ADT protein",
                       dataset_name == "covid_organ" & src_view == "RNA", "Airway mRNA",
                       dataset_name == "covid_organ" & src_view == "Protein", "Blood mRNA",
                       dataset_name == "htx_cell_views", "Cell-type mRNA")]
stopifnot(!any(is.na(sc$modality)))
sc <- sc[modality != "ADT protein"]   # the ADT view is not gene-level and is not scored
sc[, gene := toupper(str_extract(feature, "[^_]+$"))]
sc[, scored := !is.na(gene) & gene != "" & !str_detect(gene, "^LOC|^HSA-|^[0-9]+$")]
# permutation view: for COVID the modality from the name prefix. For HTX the cell type, taken from the
# feature-name prefix where there is one, because the sklearn tables assign 3 Pericytes_* features to view
# "NK" (substring match); IntegrAO and MOGONET have bare gene names, so the view column.
sc[, htx_pre := ifelse(str_detect(feature, "_"), str_remove(feature, "_[^_]*$"), base_view)]
sc[, perm_view := ifelse(dataset_name == "htx_cell_views", htx_pre, modality)]
sc <- sc[, .(method, dataset = dataset_name, view = perm_view, feature, gene, scored, view_full = view, coef)]

fr <- rbind(bulk, sc)
fr[, comp := str_match(view_full, "-(ncomp-\\d+|Factor\\d+)$")[, 2]]; fr[is.na(comp), comp := "single"]
fr[, abscoef := abs(coef)]
fr[, known := FALSE]
for (ds in names(DS_SET)) fr[dataset == ds, known := gene %in% GENE_SETS[[DS_SET[[ds]]]]]

# gene scores of all methods
ranked <- fr[scored == TRUE, .(abscoef = max(abscoef), known = known[1]), by = .(method, dataset_name = dataset, gene)]
saveRDS(ranked, file.path(BIO, "ranked_genes.rds"))

# integer ids for genes (per dataset) and feature rows (per dataset x method)
fr[, gene_id := match(gene, unique(gene)), by = dataset]
fr[, feature_id := match(paste(view, feature), unique(paste(view, feature))), by = .(dataset, method)]
fr <- fr[, .(method, dataset, view, feature_id, gene_id, known, scored, comp, abscoef)]
msg("feature rows: ", nrow(fr), "; NA coef: ", sum(is.na(fr$abscoef)))

# one row per (method, dataset, view, feature) with its row score = max |coef| over components, moved jointly
rows <- fr[, .(s = max(abscoef, na.rm = TRUE), n_comp = .N, n_na = sum(is.na(abscoef))),
           by = .(method, dataset, view, feature_id, gene_id, known, scored)]
stopifnot("a feature row has weights on an unequal number of components within a method x dataset" =
            rows[, uniqueN(n_comp), by = .(method, dataset)][, all(V1 == 1)])

# ------------------------------------------------------------------ observed scores
obs <- rows[scored == TRUE, .(g = max(s), known = known[1]), by = .(method, dataset, gene_id)]
obs_tab <- obs[, {
  R <- sum(known); N <- .N
  if (R < 3 || R == N) {
    .(auroc = numeric(), mw_p = numeric(), R = integer(), N = integer(), frac_zero = numeric(), n_unique = integer(), top10_ratio = numeric())
  } else {
    r <- rank(g); pct <- (N - r) / (N - 1)
    .(auroc = (sum(r[known]) - R * (R + 1) / 2) / (R * (N - R)),
      mw_p = suppressWarnings(wilcox.test(g[known], g[!known], alternative = "greater")$p.value),
      R = R, N = N, frac_zero = mean(g == 0), n_unique = uniqueN(g), top10_ratio = mean(pct[known] <= 0.1) / 0.1)
  }
}, by = .(method, dataset)]
obs_tab[, disease := DS_SET[dataset]]

# methods with unchanged weights must reproduce the known-gene tables; measured and known gene counts
# must match for all methods
pap_b <- fread(file.path(ROOT, "data/processed/biology_validation/known_gene_discrimination.csv"))[dataset_name %in% names(DS_SET), .(method, dataset = dataset_name, auroc_paper = auroc, p_paper = auc_p, R_paper = R, N_paper = N)]
pap_s <- fread(file.path(ROOT, "data/processed/single_cell/sc_known_gene_discrimination.csv"))[, .(method = method_raw, dataset = dataset_name, auroc_paper = auroc, p_paper = p, R_paper = R, N_paper = N)]
chk <- merge(obs_tab, rbind(pap_b, pap_s), by = c("method", "dataset"), all = TRUE)
chk[, `:=`(d_auroc = abs(auroc - auroc_paper), rd_p = abs(mw_p - p_paper) / pmax(p_paper, 1e-300), ok_RN = R == R_paper & N == N_paper)]
chk_unchanged <- chk[!method %in% TREES]
msg("reproduction: ", nrow(chk), " method x dataset pairs; unchanged methods max |dAUROC| = ", signif(max(chk_unchanged$d_auroc), 3),
    "; max relative dP = ", signif(max(chk_unchanged$rd_p), 3), "; R,N all equal = ", all(chk$ok_RN))
if (any(is.na(chk_unchanged$d_auroc)) || max(chk_unchanged$d_auroc) > 1e-6 || max(chk_unchanged$rd_p) > 1e-3 || !all(chk$ok_RN))
  stop("known-gene AUROC of the methods with unchanged weights does not reproduce")

# ------------------------------------------------------------------ permutation engine
make_job <- function(d, pool = c("scored", "view"), byte_order = FALSE) {
  pool <- match.arg(pool)
  # d: one method x dataset, one row per feature. Unscored rows take part in the permutation only if pool == "view".
  if (pool == "scored") d <- d[scored == TRUE]
  sc_rows <- which(d$scored)
  gid <- match(d$gene_id[sc_rows], unique(d$gene_id[sc_rows])); N <- max(gid)
  kn <- logical(N); kn[gid] <- d$known[sc_rows]
  # layers: j-th row of every gene, so that max-by-gene is a chain of vectorised pmax()
  ord <- order(gid); gs <- gid[ord]; fs <- sc_rows[ord]; lay <- sequence(tabulate(gs))
  layers <- lapply(seq_len(max(lay)), function(j) list(g = gs[lay == j], f = fs[lay == j]))
  # the view order fixes the order of the permutation draws: case-insensitive alphabetical, or byte order
  # for the re-run Random Forest / XGBoost weights (only the cell-type views of htx_cell_views differ)
  u <- unique(d$view)
  lv <- if (byte_order) sort(u, method = "radix") else u[order(tolower(u), u, method = "radix")]
  list(s = d$s, vidx = unname(split(seq_len(nrow(d)), factor(d$view, levels = lv))),
       layers = layers, known = kn, N = N, R = sum(kn))
}
gene_scores <- function(sp, job) {
  l <- job$layers; g <- sp[l[[1]]$f]
  if (length(l) > 1) for (j in 2:length(l)) { gj <- l[[j]]$g; g[gj] <- pmax(g[gj], sp[l[[j]]$f]) }
  g
}
perm_run <- function(job, B, seed) {
  set.seed(seed, kind = "L'Ecuyer-CMRG", sample.kind = "Rejection")
  au <- numeric(B); tp <- numeric(B); N <- job$N; R <- job$R; kn <- job$known; s <- job$s; v <- job$vidx
  c0 <- R * (R + 1) / 2; c1 <- R * (N - R)
  for (b in seq_len(B)) {
    sp <- s
    for (ix in v) sp[ix] <- s[ix[sample.int(length(ix))]]
    r <- rank(gene_scores(sp, job))
    au[b] <- (sum(r[kn]) - c0) / c1
    tp[b] <- mean(((N - r) / (N - 1))[kn] <= 0.1) / 0.1
  }
  list(auroc = au, top10 = tp)
}

# ------------------------------------------------------------------ jobs: all methods
jobs_tab <- obs_tab[, .(method, dataset)]
setorder(jobs_tab, dataset, method)
jobs_tab[, job := .I]
jobs_tab[, seed_id := job]
jobs_tab[method %in% TREES, seed_id := seq_len(.N)]     # seed index of the re-run tree weights
Bfun <- function(ds) if (ds %in% CANCER_DS) B_CANCER else B_NONCANCER
t_perm <- Sys.time()
jl <- lapply(seq_len(nrow(jobs_tab)), function(i) make_job(rows[dataset == jobs_tab$dataset[i] & method == jobs_tab$method[i]], "scored",
                                                            byte_order = jobs_tab$method[i] %in% TREES))
cl <- makeCluster(NCORES); clusterExport(cl, c("perm_run", "gene_scores"))
args <- lapply(seq_along(jl), function(i) list(job = jl[[i]], B = Bfun(jobs_tab$dataset[i]), seed = SEED + jobs_tab$seed_id[i]))
res <- parLapplyLB(cl, args, function(a) perm_run(a$job, a$B, a$seed), chunk.size = 1)
stopCluster(cl)
msg("main null: ", nrow(jobs_tab), " method x dataset pairs, ", round(as.numeric(difftime(Sys.time(), t_perm, units = "mins")), 1), " min on ", NCORES, " workers")

ns <- rbindlist(lapply(seq_along(res), function(i) {
  x <- res[[i]]$auroc; j <- jobs_tab[i]; o <- obs_tab[dataset == j$dataset & method == j$method]
  zc <- qnorm(0.95) * sqrt((o$N + 1) / (12 * o$R * (o$N - o$R)))     # AUROC at which MW p = 0.05, ties ignored
  data.table(method = j$method, dataset = j$dataset, B = length(x),
             emp_p = (1 + sum(x >= o$auroc - TOL)) / (1 + length(x)),
             null_mean = mean(x), null_sd = sd(x), null_q025 = unname(quantile(x, 0.025)), null_q975 = unname(quantile(x, 0.975)),
             null_frac_mw_nominal = mean(x >= 0.5 + zc))
}))
tab <- merge(obs_tab, ns, by = c("method", "dataset"))

# ------------------------------------------------------------------ BH families
tab[, in_main_family := !method %in% TREES]
tab[in_main_family == TRUE, `:=`(mw_fdr = p.adjust(mw_p, "BH"), emp_fdr = p.adjust(emp_p, "BH"), family_size = .N), by = dataset]
tab[, `:=`(mw_fdr12 = p.adjust(mw_p, "BH"), emp_fdr12 = p.adjust(emp_p, "BH")), by = dataset]
mk <- function(f, p) fifelse(!is.na(f) & f < 0.05, "*", fifelse(p < 0.05, "+", "ns"))
tab[, `:=`(sig_paper = mk(mw_fdr, mw_p), sig_new = mk(emp_fdr, emp_p))]
tab[, sig_change := fifelse(sig_paper == sig_new, paste0("unchanged (", sig_new, ")"), paste0(sig_paper, " -> ", sig_new))]
tab[in_main_family == FALSE, sig_change := "not in main family"]

# ------------------------------------------------------------------ cancer: method-level summary
Vstat <- function(x, mu) { z <- x - mu; z <- z[z != 0]; n <- length(z); if (!n) return(0); r <- rank(abs(z)); (sum(r[z > 0]) - n * (n + 1) / 4) / sqrt(n * (n + 1) * (2 * n + 1) / 24) }
cancer_jobs <- jobs_tab[dataset %in% CANCER_DS]
meth_sum <- rbindlist(lapply(unique(cancer_jobs$method), function(m) {
  j <- cancer_jobs[method == m]; stopifnot(nrow(j) == length(CANCER_DS))
  o <- obs_tab[method == m][match(j$dataset, dataset)]; n0 <- ns[method == m][match(j$dataset, dataset)]
  # permutations are independent between datasets, so row b of A is one draw of the 21-dataset vector
  A <- do.call(cbind, lapply(j$job, function(i) res[[i]]$auroc)); Tp <- do.call(cbind, lapply(j$job, function(i) res[[i]]$top10))
  V0 <- apply(A, 1, Vstat, mu = 0.5); Vo <- Vstat(o$auroc, 0.5)
  V0t <- apply(Tp, 1, Vstat, mu = 1); Vot <- Vstat(o$top10_ratio, 1)
  med0 <- apply(A, 1, median); nm_t <- colMeans(Tp)
  data.table(method = m, n_datasets = nrow(j),
             median_auroc = median(o$auroc), n_above_0.5 = sum(o$auroc > 0.5),
             wilcoxon_p_paper = suppressWarnings(wilcox.test(o$auroc, mu = 0.5, alternative = "greater")$p.value),
             mean_null_auroc_over_datasets = mean(n0$null_mean), max_null_auroc_mean = max(n0$null_mean),
             median_auroc_minus_null = median(o$auroc - n0$null_mean), n_above_null = sum(o$auroc > n0$null_mean),
             wilcoxon_p_null_centred = suppressWarnings(wilcox.test(o$auroc - n0$null_mean, mu = 0, alternative = "greater")$p.value),
             emp_p_signed_rank_stat = (1 + sum(V0 >= Vo - TOL)) / (1 + nrow(A)),
             emp_p_median_auroc = (1 + sum(med0 >= median(o$auroc) - TOL)) / (1 + nrow(A)),
             null_q025_median = unname(quantile(med0, .025)), null_q975_median = unname(quantile(med0, .975)),
             n_datasets_emp_p05 = sum(n0$emp_p < 0.05), n_datasets_mw_p05 = sum(o$mw_p < 0.05),
             top10_median_ratio = median(o$top10_ratio),
             top10_wilcoxon_p_paper = suppressWarnings(wilcox.test(o$top10_ratio, mu = 1, alternative = "greater")$p.value),
             top10_mean_null_ratio = mean(nm_t),
             top10_wilcoxon_p_null_centred = suppressWarnings(wilcox.test(o$top10_ratio - nm_t, mu = 0, alternative = "greater")$p.value),
             top10_emp_p_signed_rank_stat = (1 + sum(V0t >= Vot - TOL)) / (1 + nrow(A)))
}))
meth_sum[, in_main_family := !method %in% TREES]
setorder(meth_sum, -in_main_family, wilcoxon_p_null_centred)
fwrite(meth_sum, file.path(OUT, "null_cancer_summary.csv"))

# ------------------------------------------------------------------ sensitivity: permute among ALL features of the view
# (including features that do not map to a gene). Non-cancer datasets only.
noncancer <- jobs_tab[!dataset %in% CANCER_DS]
n_unscored <- rows[, .(n_feat = .N, n_unscored = sum(!scored)), by = .(dataset, method)]
js <- noncancer[n_unscored[n_unscored > 0], on = .(dataset, method), nomatch = NULL]
sr <- list()
if (nrow(js)) {
  jobs_s <- lapply(seq_len(nrow(js)), function(i) make_job(rows[dataset == js$dataset[i] & method == js$method[i]], "view",
                                                         byte_order = js$method[i] %in% TREES))
  cl <- makeCluster(NCORES); clusterExport(cl, c("perm_run", "gene_scores"))
  sr <- parLapplyLB(cl, lapply(seq_along(jobs_s), function(i) list(job = jobs_s[[i]], seed = SEED + 100000L + js$seed_id[i])),
                    function(a, B) perm_run(a$job, B, a$seed)$auroc, B = B_SENS, chunk.size = 1)
  stopCluster(cl)
}
sens_tab <- if (nrow(js)) rbindlist(lapply(seq_len(nrow(js)), function(i) {
  j <- js[i]; x <- sr[[i]]; o <- obs_tab[dataset == j$dataset & method == j$method]
  data.table(dataset = j$dataset, method = j$method, n_unscored = j$n_unscored, sens_viewpool_p = (1 + sum(x >= o$auroc - TOL)) / (1 + length(x)), sens_viewpool_null_mean = mean(x))
})) else data.table(dataset = character(), method = character(), n_unscored = integer(), sens_viewpool_p = numeric(), sens_viewpool_null_mean = numeric())

# ------------------------------------------------------------------ ignore views (multi-view datasets only)
# Permuting across ALL scored features of the dataset keeps only the feature count per gene.
jp <- noncancer[dataset %in% rows[scored == TRUE, .(nv = uniqueN(view)), by = dataset][nv > 1, dataset]]
jobs_p <- lapply(seq_len(nrow(jp)), function(i) {
  jj <- make_job(rows[dataset == jp$dataset[i] & method == jp$method[i]], "scored")
  jj$vidx <- list(seq_along(jj$s)); jj })
cl <- makeCluster(NCORES); clusterExport(cl, c("perm_run", "gene_scores"))
sr_p <- parLapplyLB(cl, lapply(seq_along(jobs_p), function(i) list(job = jobs_p[[i]], seed = SEED + 200000L + jp$seed_id[i])),
                    function(a, B) perm_run(a$job, B, a$seed)$auroc, B = B_SENS, chunk.size = 1)
stopCluster(cl)
pool_tab <- rbindlist(lapply(seq_len(nrow(jp)), function(i) {
  j <- jp[i]; x <- sr_p[[i]]; o <- obs_tab[dataset == j$dataset & method == j$method]
  data.table(dataset = j$dataset, method = j$method, acrossviews_null_mean = mean(x), acrossviews_p = (1 + sum(x >= o$auroc - TOL)) / (1 + length(x)))
}))
sens_tab <- merge(sens_tab, pool_tab, by = c("dataset", "method"), all = TRUE)

# ------------------------------------------------------------------ outputs
out <- merge(tab, sens_tab, by = c("dataset", "method"), all.x = TRUE)
out <- out[, .(disease, dataset, method, in_main_family, family_size, R, N, auroc,
               mw_p, mw_fdr, emp_p, emp_fdr, B, null_mean, null_q025, null_q975, null_sd,
               sig_paper, sig_new, sig_change, mw_fdr12, emp_fdr12, null_frac_mw_nominal,
               frac_zero, n_unique_scores = n_unique, top10_ratio, sens_viewpool_p, sens_viewpool_null_mean, acrossviews_null_mean, acrossviews_p)]
ordd <- c("autism", "DKD", "rejection", "covid", "cancer")
out[, ordr := match(disease, ordd)]; setorder(out, ordr, dataset, -auroc); out[, ordr := NULL]
fwrite(out, file.path(OUT, "null_results.csv"))
dir.create(CACHE, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.copy(CACHE_OUTPUTS, CACHE, overwrite = TRUE, copy.date = TRUE))
msg("saved to cache (", basename(CACHE), ")")
msg("done; total ", round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 1), " min")
