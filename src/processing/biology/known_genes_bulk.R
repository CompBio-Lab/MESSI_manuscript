# ==============================================================================
# known_genes_bulk.R -- known-disease-gene discrimination of the bulk feature rankings (submitted weights)
# Ranks each method's gene-level features by |coef| (max over views and components per gene) and
# measures how well the ranking separates curated disease genes from the rest:
#   known-gene AUROC (normalised Mann-Whitney U, mid-ranks), one-sided Mann-Whitney p, and the
#   top-100 Fisher odds ratio / p.
#
#
# Gene sets (data/raw/reference_known_gene_sets/): NCG cancer (COSMIC-CGC canonical), Open Targets AD + DKD
# (globalScore thresholds), SFARI autism.
#
# Feature naming handled: TCGA symbols, MOMIX `exp_SYMBOL|ENTREZ` / `exp_SYMBOL.ENTREZ` / `exp_SYMBOL`,
# Illumina ILMN_* (GSE38609), Ensembl (rosmap). GSE71669 (unknown numeric probes) left out.
#
# Inputs:  data/raw/real/oct2026/{bulk,multimodal}/all_feature_selection_results.csv
# Outputs: data/processed/biology_validation/known_gene_discrimination.csv  (method x dataset, R >= 3)
#          data/processed/biology_validation/n_known_per_dataset.csv      (known genes measured per dataset; Supp Table S2)
#
# Run: Rscript src/processing/biology/known_genes_bulk.R
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(stringr); library(here)
})
source(here::here("src/common/paths.R"))   # real_oct(), KNOWN_GENE_SETS
G   <- KNOWN_GENE_SETS
OUT <- here::here("data/processed/biology_validation"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
RUNS <- real_oct(c("bulk", "multimodal"))
stopifnot("expected the bulk and multimodal runs" = all(dir.exists(RUNS)))

# ------------------------------------------------------------------ known-gene sets
up <- function(x) toupper(unique(x[!is.na(x) & x!=""]))
ncg <- suppressMessages(read_tsv(file.path(G,"NCG_cancerdrivers_annotation_supporting_evidence.tsv"), show_col_types=FALSE))
ad  <- suppressMessages(read_tsv(file.path(G,"OT-MONDO_0004975-AD-associated-targets-10_2_2026-v26_09.tsv"), show_col_types=FALSE))
dkd <- suppressMessages(read_tsv(file.path(G,"OT-MONDO_0005016-DKD-associated-targets-10_2_2026-v26_09.tsv"), show_col_types=FALSE))
sfari <- suppressMessages(read_csv(file.path(G,"sfari_autism.csv"), show_col_types=FALSE))
GENE_SETS <- list(
  cancer = up(ncg$symbol[!is.na(ncg$cgc_annotation) & ncg$cgc_annotation!=""]),  # COSMIC-CGC canonical
  AD     = up(ad$symbol[ad$globalScore >= 0.3]),
  DKD    = up(dkd$symbol[dkd$globalScore >= 0.1]),
  autism = up(sfari$`gene-symbol`))
message("[gene sets] ", paste(names(GENE_SETS), sapply(GENE_SETS, length), sep="=", collapse=", "))

# dataset -> gene set. Cancer = 20 TCGA/momix + clinical_omics (metastasis vs primary).
CANCER_DS <- c("tcga-acc","tcga-blca","tcga-brca","tcga-esca","tcga-kich","tcga-kirc",
               "tcga-meso","tcga-skcm","tcga-stes","tcga-thca","momix-aml","momix-breast",
               "momix-colon","momix-gbm","momix-kidney","momix-liver","momix-lung",
               "momix-melanoma","momix-ovarian","momix-sarcoma","clinical_omics")
DS_SET <- c(setNames(rep("cancer", length(CANCER_DS)), CANCER_DS),
            imaging_omics = "DKD", rosmap = "AD", GSE38609 = "autism")
# gene-level views: direct symbols (RNAseq.../exp/rna), Illumina probes (mrna, GSE38609),
# Ensembl IDs (genomics, rosmap). GSE71669 (numeric probes, unknown platform) left out.
GENE_VIEWS <- c("RNAseq_HiSeq_Gene_level", "exp", "rna", "mrna", "genomics")

# Map a raw feature id to a HGNC symbol: ILMN_* via illuminaHumanv4, ENSG* via org.Hs,
# everything else assumed to already be a symbol.
suppressPackageStartupMessages({library(AnnotationDbi); library(org.Hs.eg.db); library(illuminaHumanv4.db)})
map_symbol <- function(raw) {
  raw <- as.character(raw); out <- toupper(raw)
  ilmn <- str_detect(raw, "^ILMN_"); ens <- str_detect(raw, "^ENSG")
  if (any(ilmn)) {
    m <- suppressMessages(AnnotationDbi::mapIds(illuminaHumanv4.db, keys = raw[ilmn],
          column = "SYMBOL", keytype = "PROBEID", multiVals = "first"))
    out[ilmn] <- toupper(unname(m))
  }
  if (any(ens)) {
    m <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db, keys = str_remove(raw[ens], "\\.\\d+$"),
          column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"))
    out[ens] <- toupper(unname(m))
  }
  out
}

# ------------------------------------------------------------------ load features -> ranked genes
feat <- bind_rows(lapply(RUNS, function(d){
  f <- file.path(d,"all_feature_selection_results.csv")
  # file.exists() is also FALSE for paths over the Windows path-length limit; never skip silently
  if(!file.exists(f)) stop(sprintf("cannot find expected input (path length %d): %s", nchar(f), f))
  suppressMessages(read_csv(f, show_col_types=FALSE))
})) %>% filter(dataset_name %in% names(DS_SET)) %>%
  mutate(base_view = str_remove(view, "-(ncomp-\\d+|Factor\\d+)$")) %>% filter(base_view %in% GENE_VIEWS)
stopifnot("a dataset in DS_SET has no gene-level features" = setequal(unique(feat$dataset_name), names(DS_SET)))
feat <- feat %>%
  # strip view prefix and the MOMIX Entrez suffix ("XIST|7503" or "XIST.7503"); ENSG versions handled in map_symbol
  mutate(raw = str_remove(str_remove(feature, paste0("^", base_view, "_")), "\\|\\d+$"))
# The ".ENTREZ" suffix is stripped ONLY in datasets whose gene view is in that format (5 MOMIX
# cancers: aml, liver, melanoma, ovarian, sarcoma) -- elsewhere a trailing ".1" is part of a name
# (e.g. lncRNA clone "RP11-35N6.1") and must not be cut.
dot_fmt <- feat %>% filter(!str_detect(raw, "^(ENSG|ILMN_)")) %>% group_by(dataset_name) %>%
  summarise(f = mean(str_detect(raw, "\\.\\d+$")), .groups = "drop") %>% filter(f > 0.9) %>% pull(dataset_name)
message("[parse] '.ENTREZ' gene-name format in: ", paste(dot_fmt, collapse = ", "))
feat <- feat %>%
  mutate(raw = ifelse(dataset_name %in% dot_fmt, str_remove(raw, "\\.\\d+$"), raw),
         # R make.names() turned hyphens into dots in the dot-format MOMIX files and clinical_omics
         # ("NKX2.5" = NKX2-5, "HLA.DRA" = HLA-DRA); real HGNC symbols contain no dots.
         raw = ifelse(str_detect(raw, "^(ENSG|ILMN_)"), raw, str_replace_all(raw, "\\.", "-")))
feat$gene <- map_symbol(feat$raw)
feat <- feat %>% filter(!is.na(gene), gene!="", !str_detect(gene, "^LOC|^HSA-|^\\d+$"))
ranked <- feat %>% group_by(method, dataset_name, gene) %>%
  summarise(abscoef = max(abs(coef), na.rm=TRUE), .groups="drop")

# ------------------------------------------------------------------ known genes measured per dataset (Supp Table S2)
nknown <- ranked %>% group_by(method, dataset_name) %>%
  summarise(disease = DS_SET[[dplyr::first(dataset_name)]],
            n_known = length(intersect(gene, GENE_SETS[[DS_SET[[dplyr::first(dataset_name)]]]])), .groups = "drop") %>%
  filter(n_known > 0) %>% distinct(dataset_name, disease, n_known) %>% arrange(disease, dataset_name)
write_csv(nknown, file.path(OUT, "n_known_per_dataset.csv"))

# ------------------------------------------------------------------ metric: AUROC + odds ratio
# AUROC = how well a method's |coef| ranks KNOWN disease genes above the rest
# (0.5 = random, 1 = all known genes on top), over the full ranking. Plus Fisher odds ratio / p for the top-100.
disc <- ranked %>% group_by(method, dataset_name) %>%
  group_modify(~{
    set <- GENE_SETS[[DS_SET[[.y$dataset_name]]]]
    g <- arrange(.x, desc(abscoef)); lab <- as.integer(g$gene %in% set)
    R <- sum(lab); N <- length(lab); if (R < 3) return(tibble())
    rk <- rank(g$abscoef)
    auroc <- (sum(rk[lab == 1]) - R * (R + 1) / 2) / (R * (N - R))
    auc_p <- suppressWarnings(wilcox.test(g$abscoef[lab == 1], g$abscoef[lab == 0],
                                          alternative = "greater")$p.value)
    k <- 100; hit <- sum(lab[seq_len(min(k, N))])
    or <- (hit * ((N - R) - (k - hit))) / max((R - hit) * (k - hit), 1)
    fp <- fisher.test(matrix(c(hit, R - hit, k - hit, (N - R) - (k - hit)), 2),
                      alternative = "greater")$p.value
    tibble(disease = DS_SET[[.y$dataset_name]], auroc = auroc, auc_p = auc_p,
           odds_ratio = or, fisher_p = fp, R = R, N = N)
  }) %>% ungroup()
write_csv(disc, file.path(OUT, "known_gene_discrimination.csv"))
message("[done] ", OUT)
