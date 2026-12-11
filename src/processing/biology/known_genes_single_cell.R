# ==============================================================================
# known_genes_single_cell.R -- known-disease-gene discrimination for the single-cell (pseudobulk) datasets
# Rank each method's gene-level features by |coef| and measure how well the ranking recovers known
# disease genes (known-gene AUROC, one-sided Mann-Whitney p).
# Datasets: covid_multiomics, covid_organ (COVID-19 host genes, Open Targets) and
# htx_cell_views (allograft-rejection genes, MSigDB Hallmark).
#
# View handling. Feature names are "<view>_<cell type>_<gene>" for the COVID datasets and
# "<cell type>_<gene>" for HTX; IntegrAO/MOGONET drop the view prefix ("<cell type>_<gene>" or
# bare "<gene>"). The gene symbol is the last "_"-token.
#   covid_multiomics: view "RNA"     = PBMC pseudobulk mRNA            -> scored
#                     view "Protein" = CITE-seq ADTs (CD73, CD270, ..) -> not genes, excluded
#   covid_organ:      view "RNA"     = airway pseudobulk mRNA (3,829)  -> scored
#                     view "Protein" = blood/PBMC pseudobulk mRNA (20,612; labelled
#                                      "Protein" upstream, e.g. Protein_B sw mem_CCSER1) -> scored
#   htx_cell_views:   10 cell-type views of Xenium mRNA                -> all scored
# The modality is taken from the feature-name prefix when present (RNA_/Protein_), because the
# sklearn feature table assigns 42 "Protein_*" covid_organ features to view "RNA" (substring match
# on e.g. "RNASEK"); otherwise from the view column.
# Gene-level score per method x dataset = max |coef| over cell types, views and components.
# Inputs:  data/raw/real/oct2026/{covid_only,htx_only}/all_feature_selection_results.csv,
#          data/raw/reference_known_gene_sets/, msigdbr
# Output:  data/processed/single_cell/sc_known_gene_discrimination.csv
# Run: Rscript src/processing/biology/known_genes_single_cell.R
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(stringr); library(here)
})
source(here::here("src/common/method_labels.R"))
source(here::here("src/common/paths.R"))   # real_oct(), KNOWN_GENE_SETS
OUT <- here::here("data/processed/single_cell"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
up <- function(x) toupper(unique(x[!is.na(x) & x != ""]))

# ---- gene sets ----------------------------------------------------------------
G <- KNOWN_GENE_SETS
covid_f <- Sys.glob(file.path(G, "OT-MONDO_0100096-COVID19-*.tsv"))[1]
covid <- suppressMessages(read_tsv(covid_f, show_col_types = FALSE))
COVID_GENES <- up(covid$symbol[covid$globalScore >= 0.1])
REJ_GENES <- up(msigdbr::msigdbr(species = "Homo sapiens", collection = "H") %>%
                  filter(gs_name == "HALLMARK_ALLOGRAFT_REJECTION") %>% pull(gene_symbol))
GENE_SETS <- list(covid = COVID_GENES, rejection = REJ_GENES)
message("gene sets: COVID ", length(COVID_GENES), ", rejection ", length(REJ_GENES))

DS_SET <- c(covid_multiomics = "covid", covid_organ = "covid", htx_cell_views = "rejection")

# ---- feature data ---------------------------------------------------------------
read_feat <- function(f) {
  if (!file.exists(f)) stop("cannot find expected input: ", f)
  suppressMessages(read_csv(f, show_col_types = FALSE))
}
feat <- bind_rows(read_feat(real_oct("covid_only", "all_feature_selection_results.csv")),
                  read_feat(real_oct("htx_only", "all_feature_selection_results.csv"))) %>%
  filter(dataset_name %in% names(DS_SET))
stopifnot("a single-cell dataset has no features" = setequal(unique(feat$dataset_name), names(DS_SET)))
feat <- feat %>%
  mutate(base_view = str_remove(view, "-(Factor\\d+|ncomp-\\d+)$"),
         pfx = str_match(feature, "^(RNA|Protein)_")[, 2],
         src_view = ifelse(dataset_name != "htx_cell_views" & !is.na(pfx), pfx, base_view),
         modality = case_when(
           dataset_name == "covid_multiomics" & src_view == "RNA"     ~ "PBMC mRNA",
           dataset_name == "covid_multiomics" & src_view == "Protein" ~ "ADT protein",
           dataset_name == "covid_organ"      & src_view == "RNA"     ~ "Airway mRNA",
           dataset_name == "covid_organ"      & src_view == "Protein" ~ "Blood mRNA",
           dataset_name == "htx_cell_views"                           ~ "Cell-type mRNA",
           TRUE ~ NA_character_),
         is_gene = !is.na(modality) & modality != "ADT protein",
         gene = toupper(str_extract(feature, "[^_]+$")))
stopifnot(!any(is.na(feat$modality)))
feat <- feat %>% filter(is_gene, !is.na(gene), gene != "", !str_detect(gene, "^LOC|^HSA-|^[0-9]+$"))

rank_genes <- function(d) d %>% group_by(method, dataset_name, gene) %>%
  summarise(abscoef = max(abs(coef), na.rm = TRUE), .groups = "drop")

disc_fun <- function(ranked) ranked %>% group_by(method, dataset_name) %>%
  group_modify(~{
    set <- GENE_SETS[[DS_SET[[.y$dataset_name]]]]
    lab <- as.integer(.x$gene %in% set); R <- sum(lab); N <- length(lab)
    if (R < 3 || R == N) return(tibble())
    r <- rank(.x$abscoef)
    auroc <- (sum(r[lab == 1]) - R * (R + 1) / 2) / (R * (N - R))
    p <- suppressWarnings(wilcox.test(.x$abscoef[lab == 1], .x$abscoef[lab == 0], alternative = "greater")$p.value)
    tibble(disease = DS_SET[[.y$dataset_name]], auroc = auroc, p = p, R = R, N = N,
           frac_zero = mean(.x$abscoef == 0))
  }) %>% ungroup() %>%
  mutate(method_raw = method, method = method_label(method_raw), class = method_class(method_raw))

# ---- discrimination AUROC per method x dataset (all scored mRNA) ---------------
disc <- disc_fun(rank_genes(feat))
write_csv(disc, file.path(OUT, "sc_known_gene_discrimination.csv"))
message("[done] ", file.path(OUT, "sc_known_gene_discrimination.csv"))
