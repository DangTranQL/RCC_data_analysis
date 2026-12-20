###############################################################################
# R_checkmate.R
# CheckMate 009 / 010 / 025 RCC cohorts (Braun et al. 2020, Nature Medicine,
# "Interplay of somatic alterations and immune infiltration modulates response
# to PD-1 blockade in advanced clear cell renal cell carcinoma").
#
# CONTRAST (fixed by the user):  Everolimus  vs  Nivolumab
#   logFC = Everolimus - Nivolumab.  logFC > 0 / t > 0 / NES > 0 = HIGHER /
#   ENRICHED IN EVEROLIMUS.  Every table and plot is labelled this way.
#
# INPUTS (same folder as this script):
#   NIHMS1611472-supplement-Table_S1__Clinical_and_immune_phenotype_data_...xlsx
#       one sheet; row 1 = title, row 2 = header. Columns used: SUBJID, Cohort,
#       Arm, RNA_ID (links to S4 column names), Age, Sex, MSKCC,
#       Tumor_Sample_Primary_or_Metastasis, Days_from_TumorSample_Collection_
#       and_Start_of_Trial_Therapy, ORR, Benefit, PFS, PFS_CNSR, OS, OS_CNSR,
#       ImmunoPhenotype, CD8 IF densities, and the authors' module scores
#       (Angio, Teff, Myeloid, Javelin, Merck18).
#   NIHMS1611472-supplement-Table_S4__RNA_expression__normalized_expression_matrix_.xlsx
#       sheets RNA_Expression (genes x 311 samples), ssGSEA (authors' scores),
#       CIBERSORTx (immune deconvolution). Read once and cached to
#       results_checkmate/00_cache/S4_parsed.rds (re-runs are fast).
#   S2 (MAF) and S3 (GISTIC) are not used.
#
# DATA FACTS (checked on the files):
#   * 1006 patients in S1; 311 have RNA-seq. RNA by cohort x arm:
#       CM-025: Everolimus 130, Nivolumab 120 (randomised)
#       CM-010: Nivolumab 45; CM-009: Nivolumab 16  (single-arm nivolumab)
#   * Everolimus exists ONLY in CheckMate 025.
#   * PFS / OS are in months. PFS_CNSR / OS_CNSR: despite the name, 1 = EVENT
#     (progression/death) and 0 = censored (censored patients have the long
#     follow-up times; this is re-checked at run time).
#   * Expression: authors' normalised matrix, already on a log2 scale
#     (range ~0-68, median ~24, per-gene "not detected" floor ~21; gene SDs
#     0.4-3). It is NOT counts, so voom is not used: limma-trend directly on
#     the log2 values (no further log transform). Absolute values carry an
#     offset, but differences are log2 fold changes. A scale check is done at
#     run time (log2(x+1) would be applied only if the max were > 100).
#   * All tumour samples are archival PRE-TREATMENT samples (days from sample
#     collection to start of trial therapy are all > 0); this is enforced.
#
# DESIGN
#   PRIMARY = CheckMate 025 only (the randomised everolimus vs nivolumab trial).
#     Adjusted for age, sex, MSKCC risk and tumour sample site (primary vs
#     metastasis); complete-case.
#   SENSITIVITY = all RNA cohorts, adjusting additionally for cohort. Because
#     everolimus patients exist only in CM-025, the arm effect is still
#     estimated only within CM-025 once cohort is in the model; the CM-009/010
#     nivolumab samples just add information on variance/covariates. WITHOUT a
#     cohort term the nivolumab-only cohorts would be confounded with arm.
#   IMPORTANT CAVEAT: expression is measured BEFORE treatment in a randomised
#     trial, so expression differences between arms can only arise by chance
#     (randomisation). Few or no DE genes / pathways is EXPECTED and is in
#     itself a balance check. The biologically interesting questions are the
#     survival analyses: which genes / pathways are prognostic within each arm,
#     and which are PREDICTIVE (gene x arm interaction).
#
# ANALYSES / OUTPUT  (results_checkmate/)
#   01_QC                 n / events per arm, covariate balance, KM by arm,
#                         PCA, sample distributions
#   02_DE                 limma (Everolimus - Nivolumab), adjusted + unadjusted
#   03_GSEA               GO BP, KEGG, Hallmark GSEA on limma t (dotplot, emapplot,
#                         cnetplot, ridgeplot, gseaplot2, heatplot, pathview)
#   04_expression_comparison  volcano, heatmap, boxplots (top + candidate genes)
#   05_pathway_scores     GSVA Hallmark scores + limma between arms; authors'
#                         ssGSEA, CIBERSORTx, module scores, CD8 IF, immune
#                         phenotype compared between arms
#   06_survival_genes     PFS + OS: per-gene Cox within each arm (HR per SD,
#                         BH within arm), top-30 forest per arm + combined,
#                         gene x arm interaction, KM, PH checks, survival-ranked
#                         GSEA per arm and interaction-ranked GSEA
#   07_survival_pathways  the same for Hallmark GSVA + authors' module scores
#   08_response           clinical benefit (CB vs NCB) within each arm: limma,
#                         Hallmark GSEA, logistic regression on pathway scores
#   09_sensitivity_all_cohorts  DE/GSEA/GSVA with cohort adjustment; nivolumab
#                         survival using all cohorts (stratified by cohort)
#   sessionInfo.txt
#
# GSEA follows https://learn.gencore.bio.nyu.edu/transcriptomics/gene_set_enrichment_analysis.html
#   (ranked gene list -> gseGO -> dotplot split by sign, emapplot, cnetplot,
#   ridgeplot, gseaplot -> bitr -> gseKEGG -> same plots -> pathview), with
#   these deliberate deviations:
#   - Ranking metric = limma moderated t (accounts for variance), not raw log2FC.
#     log2FC is still used to colour genes in cnetplot / heatplot / pathview.
#   - pAdjustMethod = "BH" (tutorial uses "none", which is not valid for
#     thousands of terms). All terms are stored (pvalueCutoff = 1); plots show
#     FDR < 0.05 terms, or the top terms by p if none pass (stated in subtitle).
#   - nPerm is deprecated: default multilevel algorithm with eps = 0, seed = TRUE.
#   - gseGO uses keyType = "SYMBOL" (our matrix is gene symbols) instead of
#     ENSEMBL; gseKEGG uses ENTREZ IDs from bitr(). If KEGG is not reachable
#     (no internet), MSigDB KEGG_LEGACY via GSEA(TERM2GENE=) is used instead.
#   - minGSSize = 15, maxGSSize = 500.
#   - Added check: limma::camera (Hallmark) and GSVA-score limma. Preranked GSEA permutes
#     genes and ignores inter-gene correlation, so for the between-arm comparison it can
#     report many "significant" sets although the arms differ only by chance. Interpret the
#     between-arm GSEA together with camera / GSVA (sample-level tests) - see 03 / 05.
#
# GENE FILTER: genes above the detection floor (> floor + 1 log2 unit in >= 25% of
#   samples, SD > 0.1) and protein-coding (switch protein_coding_only).
#
# Run time: roughly 20-40 min (mostly GO GSEA + plotting). Internet is needed
# the first time for msigdbr gene sets, for gseKEGG and for pathview.
###############################################################################

## ---------------------------------------------------------------------------
## 0. User settings
## ---------------------------------------------------------------------------
test_mode   <- FALSE   # TRUE = Cox loops on 300 genes only (quick code test)
data_dir    <- "."      # folder with the Table_S1 / Table_S4 xlsx files
out_root    <- "results_checkmate"

primary_cohorts   <- "CM-025"          # randomised everolimus vs nivolumab
covars            <- c("Age", "Sex", "MSKCC", "Site")
surv_endpoints    <- c("PFS", "OS")    # PFS = primary
gsea_collections  <- c("GO_BP", "KEGG", "Hallmark")
surv_gsea_collections <- c("GO_BP", "KEGG", "Hallmark")
gsea_min <- 15; gsea_max <- 500
fdr_cut  <- 0.05
n_forest <- 30      # top-N features in forest plots
n_km     <- 6       # KM plots for top-N features per arm
n_ph     <- 10      # cox.zph check for top-N features per arm
min_frac_expressed <- 0.25  # gene kept if > floor+1 in >= 25% of samples
protein_coding_only <- TRUE # restrict to protein-coding genes (org.Hs.eg.db GENETYPE)
run_sensitivity <- TRUE
pathview_extra  <- c("hsa04150", "hsa05211")  # mTOR signalling, renal cell carcinoma

## Working directory = folder of this script when run in RStudio
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
  if (nzchar(p)) setwd(dirname(p))
}
# setwd("c:/Users/qt49/Downloads/R_claude/checkmate")

## ---------------------------------------------------------------------------
## 1. Packages
## ---------------------------------------------------------------------------
cran_pkgs <- c("readxl", "ggplot2", "ggrepel", "ggridges", "litedown", "pheatmap", "survival",
               "survminer", "patchwork", "RColorBrewer", "data.table", "BiocManager")
bioc_pkgs <- c("limma", "clusterProfiler", "enrichplot", "org.Hs.eg.db", "msigdbr",
               "GSVA", "DOSE", "pathview")
miss_cran <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss_cran)) install.packages(miss_cran)
miss_bioc <- bioc_pkgs[!vapply(bioc_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss_bioc)) BiocManager::install(miss_bioc, update = FALSE, ask = FALSE)

suppressPackageStartupMessages({
  library(readxl); library(ggplot2); library(ggrepel); library(pheatmap)
  library(survival); library(survminer); library(patchwork); library(data.table)
  library(limma); library(clusterProfiler); library(enrichplot); library(DOSE)
  library(org.Hs.eg.db); library(msigdbr); library(GSVA); library(pathview)
})
options(stringsAsFactors = FALSE, warn = 1)
set.seed(2020)

## ---------------------------------------------------------------------------
## 2. Helpers
## ---------------------------------------------------------------------------
msg <- function(...) message(format(Sys.time(), "%H:%M:%S"), "  ", ...)
dir_create <- function(...) { p <- file.path(...); dir.create(p, recursive = TRUE, showWarnings = FALSE); p }
write_csv <- function(df, file) data.table::fwrite(as.data.frame(df), file)
run_section <- function(name, expr) {
  msg("==== ", name, " ====")
  t0 <- Sys.time()
  tryCatch(expr, error = function(e) message("!!! SECTION FAILED [", name, "]: ", conditionMessage(e)))
  msg("     done (", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
  invisible(NULL)
}
# every plot goes through save_plot(): a failing plot only prints a message
save_plot <- function(make, file, width = 8, height = 6, res = 150) {
  ndev <- dev.cur()
  ok <- tryCatch({
    p <- make()
    png(file, width = width, height = height, units = "in", res = res)
    if (inherits(p, "ggsurvplot")) print(p, newpage = FALSE)
    else if (inherits(p, "pheatmap")) { grid::grid.newpage(); grid::grid.draw(p$gtable) }
    else print(p)
    dev.off()
    TRUE
  }, error = function(e) {
    message("   [plot skipped] ", basename(file), ": ", conditionMessage(e)); FALSE })
  while (dev.cur() > 1 && dev.cur() != ndev) dev.off()
  if (!ok && file.exists(file)) unlink(file)    # no empty/half-drawn png files
  invisible(ok)
}
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
usable_covars <- function(d, cv) cv[vapply(cv, function(v) v %in% names(d) && length(unique(na.omit(d[[v]]))) > 1, logical(1))]
covar_matrix <- function(d, cv) {
  cv <- usable_covars(d, cv)
  if (!length(cv)) return(matrix(numeric(0), nrow(d), 0))
  mm <- model.matrix(as.formula(paste("~", paste(cv, collapse = " + "))), data = droplevels(d))[, -1, drop = FALSE]
  mm[, apply(mm, 2, function(v) length(unique(v)) > 1), drop = FALSE]
}
# drop covariate columns that are linear combinations of others / of the strata
drop_aliased <- function(Z, strata = NULL) {
  if (!ncol(Z)) return(Z)
  S <- if (is.null(strata) || length(unique(strata)) < 2) NULL else model.matrix(~ factor(strata))[, -1, drop = FALSE]
  M <- cbind(1, S, Z); q <- qr(M)
  zidx <- (ncol(M) - ncol(Z) + 1):ncol(M)
  Z[, zidx %in% q$pivot[seq_len(q$rank)], drop = FALSE]
}
hr_breaks <- c(0.1, 0.2, 0.33, 0.5, 0.67, 0.8, 1, 1.25, 1.5, 2, 3, 5, 10)

pos_label <- "Higher in Everolimus"; neg_label <- "Higher in Nivolumab"
arm_cols  <- c(Everolimus = "#D55E00", Nivolumab = "#0072B2")
arm_plot  <- function(a) factor(as.character(a), levels = c("Everolimus", "Nivolumab"))

if (test_mode) out_root <- paste0(out_root, "_TEST")
dirs <- list(
  cache = dir_create(out_root, "00_cache"),       qc   = dir_create(out_root, "01_QC"),
  de    = dir_create(out_root, "02_DE"),          gsea = dir_create(out_root, "03_GSEA"),
  expr  = dir_create(out_root, "04_expression_comparison"),
  path  = dir_create(out_root, "05_pathway_scores"),
  sg    = dir_create(out_root, "06_survival_genes"),
  sp    = dir_create(out_root, "07_survival_pathways"),
  resp  = dir_create(out_root, "08_response"),
  sens  = dir_create(out_root, "09_sensitivity_all_cohorts"))

## ---------------------------------------------------------------------------
## 3. Load data
## ---------------------------------------------------------------------------
find_file <- function(pattern) {
  f <- list.files(data_dir, pattern = pattern, full.names = TRUE)
  f <- f[!grepl("^~\\$", basename(f))]
  if (!length(f)) stop("Cannot find file matching ", pattern, " in ", normalizePath(data_dir))
  f[1]
}
f_s1 <- find_file("Table_S1__.*\\.xlsx$")
f_s4 <- find_file("Table_S4__.*\\.xlsx$")

msg("Reading clinical table S1")
clin_raw <- as.data.frame(read_excel(f_s1, sheet = 1, skip = 1, na = c("", "NA"), guess_max = 5000))

cache_file <- file.path(dirs$cache, "S4_parsed.rds")
if (file.exists(cache_file)) {
  msg("Loading cached S4 (", cache_file, ")"); s4 <- readRDS(cache_file)
} else {
  msg("Reading S4 expression workbook (~111 MB; first run only)")
  sh <- excel_sheets(f_s4)
  s4 <- list(
    expr      = read_excel(f_s4, sheet = "RNA_Expression", skip = 1, na = c("", "NA")),
    ssgsea    = if ("ssGSEA" %in% sh) read_excel(f_s4, sheet = "ssGSEA", skip = 1, na = c("", "NA")) else NULL,
    cibersort = if ("CIBERSORTx" %in% sh) read_excel(f_s4, sheet = "CIBERSORTx", skip = 1, na = c("", "NA")) else NULL)
  saveRDS(s4, cache_file)
}

## ---- expression matrix ----
e_df <- as.data.frame(s4$expr)
gn <- as.character(e_df[[1]])
expr_all <- as.matrix(e_df[, -1, drop = FALSE]); storage.mode(expr_all) <- "double"
ok <- !is.na(gn) & gn != "" & rowSums(is.na(expr_all)) == 0
expr_all <- expr_all[ok, ]; gn <- gn[ok]
o <- order(rowMeans(expr_all), decreasing = TRUE)        # duplicated symbols: keep highest mean
expr_all <- expr_all[o, ]; gn <- gn[o]
expr_all <- expr_all[!duplicated(gn), ]; rownames(expr_all) <- gn[!duplicated(gn)]
rm(e_df, gn, o, ok)

is_counts <- all(abs(expr_all - round(expr_all)) < 1e-8) && max(expr_all) > 100
if (is_counts) {
  scale_note <- "integer counts detected -> edgeR logCPM (prior.count=2) then limma-trend"
  expr_all <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(expr_all)), log = TRUE, prior.count = 2)
} else if (max(expr_all) > 100) {
  scale_note <- "non-log continuous values (max > 100) -> log2(x + 1)"
  expr_all <- log2(expr_all + 1)
} else {
  scale_note <- sprintf("already log2 scale (range %.1f-%.1f, median %.1f) -> used as is with limma-trend",
                        min(expr_all), max(expr_all), median(expr_all))
}
msg("Expression: ", nrow(expr_all), " genes x ", ncol(expr_all), " samples; ", scale_note)

## ---- clinical harmonisation ----
cr <- clin_raw
arm_u <- toupper(trimws(cr$Arm))
sex_u <- substr(toupper(trimws(cr$Sex)), 1, 1)
clin <- data.frame(
  SUBJID  = cr$SUBJID,
  Cohort  = cr$Cohort,
  Arm     = factor(ifelse(arm_u == "EVEROLIMUS", "Everolimus", ifelse(arm_u == "NIVOLUMAB", "Nivolumab", NA)),
                   levels = c("Nivolumab", "Everolimus")),      # reference = Nivolumab -> coef = Everolimus - Nivolumab
  RNA_ID  = as.character(cr$RNA_ID),
  Age     = num(cr$Age),
  Sex     = factor(ifelse(sex_u == "M", "Male", ifelse(sex_u == "F", "Female", NA)), levels = c("Male", "Female")),
  MSKCC   = factor(toupper(trimws(cr$MSKCC)), levels = c("FAVORABLE", "INTERMEDIATE", "POOR")),
  Site    = factor(c(PRIMARY = "Primary", METASTASIS = "Metastasis")[toupper(trimws(cr$Tumor_Sample_Primary_or_Metastasis))],
                   levels = c("Primary", "Metastasis")),
  Days_sample_to_tx = num(cr$Days_from_TumorSample_Collection_and_Start_of_Trial_Therapy),
  SampleType = cr$SampleType,
  ORR     = toupper(trimws(cr$ORR)),
  Benefit = toupper(trimws(cr$Benefit)),
  PFS_time = num(cr$PFS), PFS_event = num(cr$PFS_CNSR),
  OS_time  = num(cr$OS),  OS_event  = num(cr$OS_CNSR),
  ImmunoPhenotype = cr$ImmunoPhenotype,
  stringsAsFactors = FALSE)
clin$Response <- factor(ifelse(clin$ORR %in% c("CR", "PR", "CRPR"), "Responder",
                        ifelse(clin$ORR %in% c("SD", "PD"), "NonResponder", NA)),
                        levels = c("NonResponder", "Responder"))
# RNA processing batch proxy = RNA_ID prefix (EA..., P66282-..., G138701_..., RCC_...); not a
# documented variable, used only for QC tables and a DE sensitivity model
clin$RNA_batch <- ifelse(is.na(clin$RNA_ID), NA, sub("^(EA|G[0-9]+|P[0-9]+|RCC).*$", "\\1", clin$RNA_ID))
clin$CB <- factor(ifelse(clin$Benefit == "CB", "CB", ifelse(clin$Benefit == "NCB", "NCB", NA)), levels = c("NCB", "CB"))
module_cols <- intersect(c("Angio", "Teff", "Myeloid", "Javelin", "Merck18"), names(cr))
if_cols     <- intersect(c("TM_CD8_Density", "TC_CD8_Density", "TM_TC_Ratio", "TM_CD8_PERCENT", "TC_CD8_PERCENT"), names(cr))
for (v in c(module_cols, if_cols)) clin[[v]] <- num(cr[[v]])

## censor coding check: CNSR = 1 must be the event (censored pts have longer follow-up)
for (ep in c("PFS", "OS")) {
  tt_ <- clin[[paste0(ep, "_time")]]; c1 <- clin[[paste0(ep, "_event")]]
  med0 <- median(tt_[c1 == 0], na.rm = TRUE); med1 <- median(tt_[c1 == 1], na.rm = TRUE)
  msg(ep, "_CNSR: median time CNSR=0: ", round(med0, 1), " vs CNSR=1: ", round(med1, 1), " months")
  if (ep == "OS" && med0 < med1) warning("OS_CNSR = 0 has SHORTER follow-up than 1: check censor coding!")
}
msg("Event coding used: event = CNSR (1 = progression/death, 0 = censored)")

## ---- sample sets ----
in_rna <- !is.na(clin$RNA_ID) & clin$RNA_ID %in% colnames(expr_all)
msg("Clinical rows with RNA_ID matching S4 columns: ", sum(in_rna), " / ", sum(!is.na(clin$RNA_ID)))
if (sum(in_rna) < 0.9 * sum(!is.na(clin$RNA_ID))) stop("RNA_ID does not match S4 column names")
pre_tx <- is.na(clin$Days_sample_to_tx) | clin$Days_sample_to_tx >= 0
msg("Samples collected after therapy start (excluded): ", sum(in_rna & !pre_tx))
meta_all <- clin[in_rna & pre_tx & !is.na(clin$Arm), ]
rownames(meta_all) <- meta_all$RNA_ID

meta_p <- meta_all[meta_all$Cohort %in% primary_cohorts, ]
cc <- complete.cases(meta_p[, covars])
msg("Primary set (", paste(primary_cohorts, collapse = ","), "): ", nrow(meta_p),
    " RNA samples; dropped for missing covariates: ", sum(!cc))
meta_p <- droplevels(meta_p[cc, ])
print(table(meta_p$Arm))

## ---- gene filter: expressed above the detection floor ----
floor_est <- median(apply(expr_all[, meta_all$RNA_ID], 2, quantile, 0.05))
frac_expr <- rowMeans(expr_all[, meta_all$RNA_ID] > floor_est + 1)
gene_sd   <- apply(expr_all[, meta_all$RNA_ID], 1, sd)
keep_gene <- frac_expr >= min_frac_expressed & gene_sd > 0.1
expr_f <- expr_all[keep_gene, ]
msg("Detection floor ~", round(floor_est, 2), "; genes kept after expression filter: ", nrow(expr_f), " / ", nrow(expr_all))
# protein-coding only (the matrix contains many pseudogenes / snoRNAs / RP11- clones that otherwise
# dominate the top of noisy per-gene survival lists and cannot be interpreted with GO/KEGG)
if (protein_coding_only) {
  gt <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = rownames(expr_f), keytype = "SYMBOL", columns = "GENETYPE"))
  pc <- unique(gt$SYMBOL[gt$GENETYPE %in% "protein-coding"])
  expr_f <- expr_f[rownames(expr_f) %in% pc, ]
  msg("Protein-coding genes kept: ", nrow(expr_f))
}

## symbol -> entrez map (for KEGG / pathview)
sym2ent_df <- suppressWarnings(suppressMessages(
  bitr(rownames(expr_f), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)))
sym2ent_df <- sym2ent_df[!duplicated(sym2ent_df$SYMBOL), ]
sym2ent <- setNames(sym2ent_df$ENTREZID, sym2ent_df$SYMBOL)
msg("Symbols mapped to ENTREZ: ", length(sym2ent), " / ", nrow(expr_f))

## ---- gene sets ----
get_msig <- function(collection, subcollection = NULL) {
  df <- tryCatch(msigdbr(species = "Homo sapiens", collection = collection, subcollection = subcollection),
                 error = function(e) msigdbr(species = "Homo sapiens", category = collection, subcategory = subcollection))
  df <- as.data.frame(df)
  data.frame(gs_name = df$gs_name, gene_symbol = df$gene_symbol)
}
hallmark_t2g <- unique(get_msig("H"))
hallmark_list <- split(hallmark_t2g$gene_symbol, hallmark_t2g$gs_name)
kegg_legacy_t2g <- NULL
get_kegg_legacy <- function() {
  if (is.null(kegg_legacy_t2g)) kegg_legacy_t2g <<- unique(get_msig("C2", "CP:KEGG_LEGACY"))
  kegg_legacy_t2g
}

## ---------------------------------------------------------------------------
## 4. Analysis functions
## ---------------------------------------------------------------------------
## limma: group variable with reference level first; coefficient = level2 - level1
run_limma <- function(mat, meta, group = "Arm", cv = covars, trend = TRUE,
                      pos = pos_label, neg = neg_label) {
  meta <- droplevels(meta)
  cv <- usable_covars(meta, cv)
  f <- as.formula(paste("~", paste(c(group, cv), collapse = " + ")))
  design <- model.matrix(f, data = meta)
  coef_name <- paste0(group, levels(meta[[group]])[2])
  q <- qr(design)                       # drop aliased columns (e.g. MSKCC 'UNKNOWN' == one cohort)
  if (q$rank < ncol(design)) {
    drop <- setdiff(colnames(design)[q$pivot[-seq_len(q$rank)]], coef_name)
    message("   limma: dropping aliased design column(s): ", paste(drop, collapse = ", "))
    design <- design[, setdiff(colnames(design), drop), drop = FALSE]
  }
  fit <- eBayes(lmFit(mat[, rownames(meta), drop = FALSE], design), trend = trend, robust = TRUE)
  tt <- topTable(fit, coef = coef_name, number = Inf, sort.by = "P")
  data.frame(feature = rownames(tt), tt, direction = ifelse(tt$logFC > 0, pos, neg),
             check.names = FALSE, row.names = NULL)
}

## GSEA plots for one result (dotplot / emap / cnet / ridge / gseaplot2 / heatplot / NES bars)
gsea_plots <- function(res, fc, prefix, title, pos = pos_label, neg = neg_label, metric = "limma t") {
  df <- as.data.frame(res)
  if (!nrow(df)) { message("   no gene sets tested: ", basename(prefix)); return(invisible()) }
  df <- df[order(df$pvalue), ]
  nsig <- sum(df$p.adjust < fdr_cut, na.rm = TRUE)
  res_p <- res
  if (nsig > 0) {
    res_p@result <- res@result[!is.na(res@result$p.adjust) & res@result$p.adjust < fdr_cut, , drop = FALSE]
    sub <- sprintf("%d sets with FDR < %.2f (NES > 0 = %s)", nsig, fdr_cut, pos)
  } else {
    res_p@result <- res@result[order(res@result$pvalue), , drop = FALSE]
    sub <- sprintf("NO set with FDR < %.2f: top sets by p shown (not significant). NES > 0 = %s", fdr_cut, pos)
  }
  sign_lab <- as_labeller(c(activated = paste0("NES>0: ", pos), suppressed = paste0("NES<0: ", neg)))
  fc <- fc[!is.na(fc)]
  save_plot(function() dotplot(res_p, showCategory = 10, split = ".sign", label_format = 45) +
              facet_grid(. ~ .sign, labeller = sign_lab) + ggtitle(title, subtitle = sub),
            paste0(prefix, "_dotplot.png"), 12, 8)
  save_plot(function() {
    x <- pairwise_termsim(res_p, showCategory = min(30, nrow(res_p@result)))
    emapplot(x, showCategory = 30) + ggtitle(paste(title, "- enrichment map"), subtitle = sub)
  }, paste0(prefix, "_emapplot.png"), 12, 10)
  save_plot(function() {
    p <- tryCatch(cnetplot(res_p, showCategory = 3, foldChange = fc),
                  error = function(e) cnetplot(res_p, showCategory = 3, color.params = list(foldChange = fc)))
    p <- tryCatch(suppressMessages(p + scale_colour_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                                                             midpoint = 0, name = "effect")), error = function(e) p)
    p + ggtitle(paste(title, "- gene-concept network (top 3 sets)"), subtitle = "gene colour = log2FC / effect")
  }, paste0(prefix, "_cnetplot.png"), 13, 11)
  save_plot(function() ridgeplot(res_p, showCategory = 20, label_format = 45) +
              labs(x = paste0("ranking metric (", metric, ")")) + ggtitle(title, subtitle = sub),
            paste0(prefix, "_ridgeplot.png"), 11, 10)
  save_plot(function() heatplot(res_p, foldChange = fc, showCategory = 5) + ggtitle(paste(title, "- heatplot")),
            paste0(prefix, "_heatplot.png"), 16, 5)
  top_up <- df[df$NES > 0, ][1, ]; top_dn <- df[df$NES < 0, ][1, ]
  for (tp in list(list(top_up, "top_up"), list(top_dn, "top_down"))) {
    r <- tp[[1]]
    if (is.na(r$ID)) next
    save_plot(function() gseaplot2(res, geneSetID = r$ID,
                                   title = sprintf("%s\nNES = %.2f, FDR = %.3g (%s)", r$Description, r$NES, r$p.adjust,
                                                   ifelse(r$NES > 0, pos, neg))),
              paste0(prefix, "_gseaplot2_", tp[[2]], ".png"), 9, 7)
  }
  if (!is.na(top_up$ID))   # tutorial-style gseaplot (by = "all")
    save_plot(function() gseaplot(res, by = "all", geneSetID = top_up$ID, title = top_up$Description),
              paste0(prefix, "_gseaplot_tutorial_top_up.png"), 9, 7)
  ids3 <- head(df$ID[df$NES > 0], 3)
  if (length(ids3) > 1)
    save_plot(function() gseaplot2(res, geneSetID = ids3, title = paste("Top sets with NES>0 -", pos)),
              paste0(prefix, "_gseaplot2_top3_up.png"), 10, 7)
  save_plot(function() {
    d <- rbind(head(df[df$NES > 0, ], 15), head(df[df$NES < 0, ], 15))
    d$Description <- substr(d$Description, 1, 60)
    d$Description <- factor(d$Description, levels = unique(d$Description[order(d$NES)]))
    d$sig <- ifelse(d$p.adjust < fdr_cut, paste0("FDR<", fdr_cut), "n.s.")
    ggplot(d, aes(NES, Description, fill = NES > 0, alpha = sig)) + geom_col() +
      scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#2166AC"),
                        labels = c(`TRUE` = pos, `FALSE` = neg), name = NULL) +
      scale_alpha_manual(values = c(0.4, 1), breaks = c("n.s.", paste0("FDR<", fdr_cut)), name = NULL) +
      labs(title = title, subtitle = "top 15 sets each direction (by p)", y = NULL) + theme_bw(10)
  }, paste0(prefix, "_NES_barplot.png"), 11, 8)
  invisible()
}

run_pathview <- function(fc_sym, ids, outdir, suffix) {
  ent <- sym2ent[names(fc_sym)]
  g <- fc_sym[!is.na(ent)]; names(g) <- ent[!is.na(ent)]
  g <- g[order(-abs(g))]; g <- g[!duplicated(names(g))]
  lim <- signif(max(abs(quantile(g, c(0.01, 0.99), na.rm = TRUE))), 2)
  pv_dir <- dir_create(outdir, "pathview")
  old <- setwd(normalizePath(pv_dir)); on.exit(setwd(old), add = TRUE)
  ids <- unique(ids[!grepl("^hsa01[0-2]", ids)])   # global/overview maps (hsa011xx/012xx) cannot be drawn by pathview
  for (id in ids) {
    tryCatch(suppressMessages(pathview(gene.data = g, pathway.id = sub("^hsa", "", id), species = "hsa",
                                       out.suffix = suffix, limit = list(gene = lim, cpd = 1),
                                       low = list(gene = "#2166AC", cpd = "blue"), mid = list(gene = "white", cpd = "grey"),
                                       high = list(gene = "#B2182B", cpd = "yellow"))),
             error = function(e) message("   [pathview skipped] ", id, ": ", conditionMessage(e)))
  }
}

## run GSEA on GO BP / KEGG / Hallmark for a named statistic (names = gene symbols)
gsea_run_all <- function(stat, fc, label, outdir, pos = pos_label, neg = neg_label,
                         collections = gsea_collections, metric = "limma t", pathview_ids = NULL) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  stat <- stat[is.finite(stat) & !is.na(names(stat))]
  stat <- stat[!duplicated(names(stat))]
  gl_sym <- sort(stat, decreasing = TRUE)
  fc <- fc[names(gl_sym)]
  out <- list()
  for (coll in collections) {
    msg("   GSEA ", label, " / ", coll)
    res <- NULL; res_read <- NULL; kegg_native <- FALSE
    if (coll == "GO_BP") {
      res <- tryCatch(gseGO(geneList = gl_sym, ont = "BP", OrgDb = org.Hs.eg.db, keyType = "SYMBOL",
                            minGSSize = gsea_min, maxGSSize = gsea_max, pvalueCutoff = 1,
                            pAdjustMethod = "BH", eps = 0, seed = TRUE, verbose = FALSE),
                      error = function(e) { message("   gseGO failed: ", conditionMessage(e)); NULL })
      res_read <- res
    } else if (coll == "Hallmark") {
      res <- tryCatch(GSEA(gl_sym, TERM2GENE = hallmark_t2g, minGSSize = gsea_min, maxGSSize = gsea_max,
                           pvalueCutoff = 1, pAdjustMethod = "BH", eps = 0, seed = TRUE, verbose = FALSE),
                      error = function(e) { message("   Hallmark GSEA failed: ", conditionMessage(e)); NULL })
      res_read <- res
    } else if (coll == "KEGG") {
      ent <- sym2ent[names(gl_sym)]
      gl_ent <- gl_sym[!is.na(ent)]; names(gl_ent) <- ent[!is.na(ent)]
      gl_ent <- gl_ent[order(-abs(gl_ent))]; gl_ent <- sort(gl_ent[!duplicated(names(gl_ent))], decreasing = TRUE)
      res <- tryCatch(gseKEGG(geneList = gl_ent, organism = "hsa", keyType = "kegg", minGSSize = gsea_min,
                              maxGSSize = gsea_max, pvalueCutoff = 1, pAdjustMethod = "BH", eps = 0,
                              seed = TRUE, verbose = FALSE),
                      error = function(e) { message("   gseKEGG failed (", conditionMessage(e),
                                                    ") -> MSigDB KEGG_LEGACY fallback"); NULL })
      if (!is.null(res)) {
        kegg_native <- TRUE
        res_read <- tryCatch(setReadable(res, OrgDb = org.Hs.eg.db, keyType = "ENTREZID"), error = function(e) res)
      } else {
        res <- tryCatch(GSEA(gl_sym, TERM2GENE = get_kegg_legacy(), minGSSize = gsea_min, maxGSSize = gsea_max,
                             pvalueCutoff = 1, pAdjustMethod = "BH", eps = 0, seed = TRUE, verbose = FALSE),
                        error = function(e) { message("   KEGG fallback failed: ", conditionMessage(e)); NULL })
        res_read <- res
      }
    }
    if (is.null(res)) next
    tab <- as.data.frame(res_read)
    tab$direction <- ifelse(tab$NES > 0, pos, neg)
    write_csv(tab, file.path(outdir, paste0(label, "_", coll, "_GSEA.csv")))
    saveRDS(list(gsea = res, readable = res_read, geneList = gl_sym, foldChange = fc),
            file.path(outdir, paste0(label, "_", coll, "_GSEA.rds")))
    msg("     ", nrow(tab), " sets tested; FDR<", fdr_cut, ": ", sum(tab$p.adjust < fdr_cut),
        " (", sum(tab$p.adjust < fdr_cut & tab$NES > 0), " ", pos, ")")
    gsea_plots(res_read, fc, file.path(outdir, paste0(label, "_", coll)),
               title = paste0(label, " - ", coll, " GSEA"), pos = pos, neg = neg, metric = metric)
    if (coll == "KEGG" && !is.null(pathview_ids)) {
      ids <- pathview_ids
      if (kegg_native) ids <- c(head(as.data.frame(res)$ID[order(as.data.frame(res)$pvalue)], 3), ids)
      run_pathview(fc, ids, outdir, suffix = label)
    }
    out[[coll]] <- res
  }
  invisible(out)
}

## ---- Cox screens (one fit per feature, coxph.fit for speed) ----
cox_screen <- function(X, time, event, Z, strata = NULL) {
  y <- Surv(time, event)
  st <- if (is.null(strata)) NULL else as.integer(factor(strata))
  ctrl <- coxph.control()
  res <- matrix(NA_real_, nrow(X), 3, dimnames = list(rownames(X), c("coef", "se", "converged")))
  for (i in seq_len(nrow(X))) {
    if (i %% 2000 == 0) msg("      ", i, " / ", nrow(X))
    z <- as.numeric(scale(X[i, ]))
    if (!all(is.finite(z))) next
    fit <- tryCatch(coxph.fit(cbind(z = z, Z), y, strata = st, offset = NULL, init = NULL, control = ctrl,
                              weights = NULL, method = "efron", rownames = NULL, resid = FALSE),
                    error = function(e) NULL)
    if (is.null(fit) || !is.finite(fit$coefficients[1])) next
    res[i, ] <- c(fit$coefficients[1], sqrt(fit$var[1, 1]), as.numeric(fit$iter < ctrl$iter.max))
  }
  d <- data.frame(feature = rownames(res), n = length(time), events = sum(event),
                  coef = res[, "coef"], se = res[, "se"], row.names = NULL)
  d$HR <- exp(d$coef); d$CI_low <- exp(d$coef - 1.96 * d$se); d$CI_high <- exp(d$coef + 1.96 * d$se)
  d$z <- d$coef / d$se; d$p <- 2 * pnorm(-abs(d$z)); d$FDR <- p.adjust(d$p, "BH")
  d$converged <- res[, "converged"] == 1
  d$direction <- ifelse(d$HR > 1, "higher = worse (HR>1)", "higher = better (HR<1)")
  d[order(d$p), ]
}

## gene x arm interaction: z + ArmEverolimus + z:ArmEverolimus + covariates (z = pooled SD)
cox_interaction_screen <- function(X, time, event, armE, Z, strata = NULL) {
  y <- Surv(time, event)
  st <- if (is.null(strata)) NULL else as.integer(factor(strata))
  ctrl <- coxph.control()
  res <- matrix(NA_real_, nrow(X), 6, dimnames = list(rownames(X), c("b1", "b3", "v11", "v33", "v13", "conv")))
  for (i in seq_len(nrow(X))) {
    if (i %% 2000 == 0) msg("      ", i, " / ", nrow(X))
    z <- as.numeric(scale(X[i, ]))
    if (!all(is.finite(z))) next
    xm <- cbind(z = z, armE = armE, z_armE = z * armE, Z)
    fit <- tryCatch(coxph.fit(xm, y, strata = st, offset = NULL, init = NULL, control = ctrl,
                              weights = NULL, method = "efron", rownames = NULL, resid = FALSE),
                    error = function(e) NULL)
    if (is.null(fit) || any(!is.finite(fit$coefficients[c(1, 3)]))) next
    V <- fit$var
    res[i, ] <- c(fit$coefficients[1], fit$coefficients[3], V[1, 1], V[3, 3], V[1, 3], as.numeric(fit$iter < ctrl$iter.max))
  }
  b1 <- res[, "b1"]; b3 <- res[, "b3"]
  se_n <- sqrt(res[, "v11"]); se_e <- sqrt(res[, "v11"] + res[, "v33"] + 2 * res[, "v13"]); se_i <- sqrt(res[, "v33"])
  d <- data.frame(feature = rownames(res),
                  HR_Nivolumab = exp(b1), HR_Nivolumab_low = exp(b1 - 1.96 * se_n), HR_Nivolumab_high = exp(b1 + 1.96 * se_n),
                  p_Nivolumab = 2 * pnorm(-abs(b1 / se_n)),
                  HR_Everolimus = exp(b1 + b3), HR_Everolimus_low = exp(b1 + b3 - 1.96 * se_e),
                  HR_Everolimus_high = exp(b1 + b3 + 1.96 * se_e), p_Everolimus = 2 * pnorm(-abs((b1 + b3) / se_e)),
                  ratio_HR_Evero_vs_Nivo = exp(b3), z_interaction = b3 / se_i, row.names = NULL)
  d$p_interaction <- 2 * pnorm(-abs(d$z_interaction)); d$FDR_interaction <- p.adjust(d$p_interaction, "BH")
  d$converged <- res[, "conv"] == 1
  d[order(d$p_interaction), ]
}

forest_plot <- function(d, title, n = n_forest, col = "black", xlab = "HR per 1 SD (95% CI)") {
  d <- head(d[!is.na(d$p), ][order(d$p[!is.na(d$p)]), ], n)
  d$lab <- sprintf("%s (FDR %.2g)", d$feature, d$FDR)
  d$lab <- factor(d$lab, levels = d$lab[order(d$HR)])
  ggplot(d, aes(HR, lab, colour = HR > 1)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
    geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0.25, orientation = "y") + geom_point(size = 2) +
    scale_x_log10(breaks = hr_breaks) + scale_colour_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#2166AC"),
                                          labels = c(`TRUE` = "higher = worse", `FALSE` = "higher = better"), name = NULL) +
    labs(title = title, x = xlab, y = NULL) + theme_bw(10) + theme(legend.position = "bottom")
}

km_plot <- function(x, time, event, title) {
  d <- data.frame(time = time, event = event, grp = factor(ifelse(x > median(x), "High", "Low"), levels = c("Low", "High")))
  if (length(unique(d$grp)) < 2) stop("median split gives one group")
  fit <- survfit(Surv(time, event) ~ grp, data = d)
  ggsurvplot(fit, data = d, pval = TRUE, risk.table = TRUE, conf.int = FALSE, palette = c("#2166AC", "#B2182B"),
             legend.labs = c("Low (<= median)", "High (> median)"), legend.title = "Group", xlab = "Months",
             title = title, risk.table.height = 0.25, ggtheme = theme_bw(10))
}

ph_check <- function(X, feats, md, tcol, ecol, cv) {
  cv <- usable_covars(md, cv)
  out <- lapply(feats, function(f) {
    d <- md; d$z <- as.numeric(scale(X[f, rownames(md)]))
    fo <- as.formula(paste0("Surv(", tcol, ", ", ecol, ") ~ ", paste(c("z", cv), collapse = " + ")))
    tryCatch({
      zp <- cox.zph(coxph(fo, data = d))$table
      data.frame(feature = f, zph_p_feature = zp["z", "p"], zph_p_global = zp["GLOBAL", "p"])
    }, error = function(e) data.frame(feature = f, zph_p_feature = NA, zph_p_global = NA))
  })
  d <- do.call(rbind, out); d$PH_violation_feature <- d$zph_p_feature < 0.05; d
}

## full survival suite for one feature matrix (genes or pathway scores)
survival_suite <- function(X, meta, outdir, feature_type = "gene", strata_var = NULL,
                           arms = c("Everolimus", "Nivolumab"), do_interaction = TRUE,
                           do_gsea = FALSE, cv = covars) {
  all_res <- list()
  for (ep in surv_endpoints) {
    tcol <- paste0(ep, "_time"); ecol <- paste0(ep, "_event")
    ep_dir <- dir_create(outdir, ep)
    per_arm <- list()
    for (arm in arms) {
      md <- droplevels(meta[meta$Arm == arm & !is.na(meta[[tcol]]) & !is.na(meta[[ecol]]), ])
      if (nrow(md) < 20) { message("   too few samples in ", arm); next }
      Z <- drop_aliased(covar_matrix(md, cv), if (!is.null(strata_var)) md[[strata_var]] else NULL)
      st <- if (!is.null(strata_var)) md[[strata_var]] else NULL
      msg("   ", ep, " / ", arm, ": n = ", nrow(md), ", events = ", sum(md[[ecol]]), "; Cox on ", nrow(X), " ", feature_type, "s")
      r <- cox_screen(X[, rownames(md), drop = FALSE], md[[tcol]], md[[ecol]], Z, strata = st)
      r$arm <- arm
      write_csv(r, file.path(ep_dir, sprintf("%s_Cox_%s_%s.csv", ep, feature_type, arm)))
      per_arm[[arm]] <- r
      adj_txt <- paste0("adj. ", paste(usable_covars(md, cv), collapse = ", "), if (!is.null(st)) paste0(", strata(", strata_var, ")") else "")
      save_plot(function() forest_plot(r, sprintf("%s - %s arm: top %d %ss (n=%d, %d events)\nCox HR per 1 SD, %s",
                                                  ep, arm, n_forest, feature_type, nrow(md), sum(md[[ecol]]), adj_txt)),
                file.path(ep_dir, sprintf("%s_top%d_forest_%s_%s.png", ep, n_forest, feature_type, arm)), 8, 9)
      km_dir <- dir_create(ep_dir, "KM")
      for (f in head(r$feature[!is.na(r$p)], n_km)) {
        rr <- r[r$feature == f, ]
        save_plot(function() km_plot(X[f, rownames(md)], md[[tcol]], md[[ecol]],
                                     sprintf("%s - %s arm: %s (median split)\nadjusted Cox HR/SD %.2f, p=%.2g, FDR=%.2g",
                                             ep, arm, f, rr$HR, rr$p, rr$FDR)),
                  file.path(km_dir, sprintf("KM_%s_%s_%s.png", ep, arm, make.names(f))), 7, 7)
      }
      ph <- ph_check(X, head(r$feature[!is.na(r$p)], n_ph), md, tcol, ecol, cv)
      write_csv(ph, file.path(ep_dir, sprintf("%s_PHcheck_top%d_%s_%s.csv", ep, n_ph, feature_type, arm)))
      if (do_gsea && feature_type == "gene") {
        gsea_run_all(setNames(r$z, r$feature), setNames(r$coef, r$feature),
                     label = paste0(ep, "_", arm), outdir = dir_create(ep_dir, paste0("GSEA_", arm)),
                     pos = "higher expr = higher hazard", neg = "higher expr = lower hazard",
                     collections = surv_gsea_collections, metric = "Cox Wald z")
      }
    }
    if (length(per_arm) == 2) {
      save_plot(function() {
        p1 <- forest_plot(per_arm[[1]], paste0(names(per_arm)[1], " arm"))
        p2 <- forest_plot(per_arm[[2]], paste0(names(per_arm)[2], " arm"))
        (p1 | p2) + plot_annotation(title = sprintf("%s: top %d %ss by Cox p within each arm (HR per 1 SD, adjusted)", ep, n_forest, feature_type))
      }, file.path(ep_dir, sprintf("%s_top%d_forest_%s_BOTH_arms.png", ep, n_forest, feature_type)), 15, 9)
      # overlap / concordance of within-arm effects
      m <- merge(per_arm[[1]][, c("feature", "z")], per_arm[[2]][, c("feature", "z")], by = "feature", suffixes = paste0("_", names(per_arm)))
      save_plot(function() {
        xs <- paste0("z_", names(per_arm)[1]); ys <- paste0("z_", names(per_arm)[2])
        top <- m[order(-pmax(abs(m[[xs]]), abs(m[[ys]]))), ][1:min(15, nrow(m)), ]
        ggplot(m, aes(.data[[xs]], .data[[ys]])) + geom_point(alpha = 0.3, size = 0.7) +
          geom_hline(yintercept = 0, colour = "grey50") + geom_vline(xintercept = 0, colour = "grey50") +
          geom_text_repel(data = top, aes(label = feature), size = 3, max.overlaps = 30) +
          labs(title = sprintf("%s: Cox Wald z per %s, %s vs %s arm", ep, feature_type, names(per_arm)[1], names(per_arm)[2]),
               subtitle = sprintf("Spearman rho = %.2f (positive z = higher expression -> higher hazard)",
                                  cor(m[[xs]], m[[ys]], method = "spearman", use = "complete.obs"))) + theme_bw(10)
      }, file.path(ep_dir, sprintf("%s_Coxz_scatter_%s_arms.png", ep, feature_type)), 8, 7)
    }
    ## predictive test: feature x arm interaction (pooled over both arms)
    if (do_interaction && all(c("Everolimus", "Nivolumab") %in% meta$Arm)) {
      md <- droplevels(meta[!is.na(meta[[tcol]]) & !is.na(meta[[ecol]]), ])
      Z <- drop_aliased(covar_matrix(md, cv), if (!is.null(strata_var)) md[[strata_var]] else NULL)
      st <- if (!is.null(strata_var)) md[[strata_var]] else NULL
      msg("   ", ep, ": ", feature_type, " x arm interaction (n = ", nrow(md), ")")
      ri <- cox_interaction_screen(X[, rownames(md), drop = FALSE], md[[tcol]], md[[ecol]],
                                   as.numeric(md$Arm == "Everolimus"), Z, strata = st)
      write_csv(ri, file.path(ep_dir, sprintf("%s_Cox_%s_x_arm_interaction.csv", ep, feature_type)))
      per_arm[["interaction"]] <- ri
      save_plot(function() {
        top <- head(ri[!is.na(ri$p_interaction), ], n_forest)
        long <- rbind(data.frame(feature = top$feature, arm = "Everolimus", HR = top$HR_Everolimus,
                                 lo = top$HR_Everolimus_low, hi = top$HR_Everolimus_high, p_int = top$p_interaction, fdr = top$FDR_interaction),
                      data.frame(feature = top$feature, arm = "Nivolumab", HR = top$HR_Nivolumab,
                                 lo = top$HR_Nivolumab_low, hi = top$HR_Nivolumab_high, p_int = top$p_interaction, fdr = top$FDR_interaction))
        long$lab <- sprintf("%s (p_int %.1e, FDR %.2g)", long$feature, long$p_int, long$fdr)
        long$lab <- factor(long$lab, levels = rev(unique(long$lab)))
        ggplot(long, aes(HR, lab, colour = arm)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
          geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.3, orientation = "y", position = position_dodge(0.6)) +
          geom_point(position = position_dodge(0.6), size = 2) + scale_x_log10(breaks = hr_breaks) +
          scale_colour_manual(values = arm_cols) +
          labs(title = sprintf("%s: top %d %ss by %s x arm interaction (predictive test)", ep, n_forest, feature_type, feature_type),
               subtitle = "HR per 1 SD (pooled SD) within each arm from one interaction model, adjusted",
               x = "HR per 1 SD (95% CI)", y = NULL, colour = NULL) + theme_bw(10) + theme(legend.position = "bottom")
      }, file.path(ep_dir, sprintf("%s_top%d_forest_%s_x_arm_interaction.png", ep, n_forest, feature_type)), 9, 10)
      if (do_gsea && feature_type == "gene") {
        gsea_run_all(setNames(ri$z_interaction, ri$feature), setNames(log(ri$ratio_HR_Evero_vs_Nivo), ri$feature),
                     label = paste0(ep, "_interaction"), outdir = dir_create(ep_dir, "GSEA_interaction"),
                     pos = "more adverse in Everolimus", neg = "more adverse in Nivolumab",
                     collections = surv_gsea_collections, metric = "interaction Wald z")
      }
    }
    all_res[[ep]] <- per_arm
  }
  invisible(all_res)
}

## generic between-arm comparison of small feature families (lm adjusted + Wilcoxon)
compare_small <- function(mat, meta, family, outdir, cv = covars) {
  meta <- droplevels(meta); cvu <- usable_covars(meta, cv)
  rows <- lapply(rownames(mat), function(f) {
    d <- meta; d$y <- as.numeric(mat[f, rownames(meta)]); d <- d[!is.na(d$y), ]
    if (length(unique(d$Arm)) < 2 || nrow(d) < 10) return(NULL)
    fit <- lm(as.formula(paste("y ~", paste(c("Arm", cvu), collapse = " + "))), data = d)
    co <- summary(fit)$coefficients["ArmEverolimus", ]
    data.frame(family = family, feature = f, n_Everolimus = sum(d$Arm == "Everolimus"), n_Nivolumab = sum(d$Arm == "Nivolumab"),
               median_Everolimus = median(d$y[d$Arm == "Everolimus"]), median_Nivolumab = median(d$y[d$Arm == "Nivolumab"]),
               diff_adj_Evero_minus_Nivo = co[1], p_adj_lm = co[4],
               p_wilcox = suppressWarnings(wilcox.test(y ~ Arm, data = d)$p.value))
  })
  r <- do.call(rbind, rows)
  if (is.null(r)) return(NULL)
  r$FDR_adj_lm <- p.adjust(r$p_adj_lm, "BH"); r$FDR_wilcox <- p.adjust(r$p_wilcox, "BH")
  r$direction <- ifelse(r$diff_adj_Evero_minus_Nivo > 0, pos_label, neg_label)
  write_csv(r, file.path(outdir, paste0(family, "_Everolimus_vs_Nivolumab.csv")))
  save_plot(function() {
    long <- do.call(rbind, lapply(rownames(mat), function(f)
      data.frame(feature = f, value = as.numeric(mat[f, rownames(meta)]), Arm = arm_plot(meta$Arm))))
    long <- long[!is.na(long$value), ]
    lab <- setNames(sprintf("%s\nadj p=%.2g, FDR=%.2g", r$feature, r$p_adj_lm, r$FDR_adj_lm), r$feature)
    long$feature <- factor(lab[long$feature], levels = lab)
    ggplot(long, aes(Arm, value, fill = Arm)) + geom_boxplot(outlier.shape = NA, alpha = 0.6) +
      geom_jitter(width = 0.2, size = 0.6, alpha = 0.5) + facet_wrap(~feature, scales = "free_y") +
      scale_fill_manual(values = arm_cols) + labs(title = paste(family, "- Everolimus vs Nivolumab (pre-treatment)"), x = NULL) +
      theme_bw(9) + theme(legend.position = "none")
  }, file.path(outdir, paste0(family, "_boxplots.png")), 3 + 2.2 * min(5, nrow(mat)), 2 + 2.4 * ceiling(nrow(mat) / 5))
  r
}

## ---------------------------------------------------------------------------
## 5. QC
## ---------------------------------------------------------------------------
run_section("01 QC", {
  # sample flow
  flow <- data.frame(step = c("S1 patients", "with RNA_ID in S4", "pre-treatment sample", "primary cohort(s)", "complete covariates"),
                     n = c(nrow(clin), sum(in_rna), nrow(meta_all), sum(meta_all$Cohort %in% primary_cohorts), nrow(meta_p)))
  write_csv(flow, file.path(dirs$qc, "sample_flow.csv"))
  write_csv(as.data.frame.matrix(table(meta_all$Cohort, meta_all$Arm)), file.path(dirs$qc, "RNA_samples_cohort_by_arm.csv"))
  tb <- table(meta_p$RNA_batch, meta_p$Arm)
  write_csv(data.frame(RNA_batch = rownames(tb), as.data.frame.matrix(tb),
                       fisher_p_all = tryCatch(fisher.test(tb, simulate.p.value = TRUE, B = 1e4)$p.value, error = function(e) NA)),
            file.path(dirs$qc, "RNA_batch_proxy_by_arm.csv"))
  write_csv(data.frame(item = c("expression_scale", "n_genes_total", "n_genes_filtered", "detection_floor"),
                       value = c(scale_note, nrow(expr_all), nrow(expr_f), round(floor_est, 3))),
            file.path(dirs$qc, "expression_scale_and_filter.csv"))
  # n / events / balance per arm (primary set)
  E <- meta_p$Arm == "Everolimus"; N <- meta_p$Arm == "Nivolumab"
  pct <- function(x) sprintf("%d (%.0f%%)", sum(x, na.rm = TRUE), 100 * mean(x, na.rm = TRUE))
  medsurv <- function(t, e) { s <- summary(survfit(Surv(t, e) ~ 1))$table; sprintf("%.1f", s["median"]) }
  bal <- data.frame(
    variable = c("N", "Age, median [IQR]", "Female", "MSKCC favorable", "MSKCC intermediate", "MSKCC poor",
                 "Metastasis sample", "PFS events", "PFS median (months, KM)", "OS events", "OS median (months, KM)",
                 "Responders (CR/PR)", "Clinical benefit CB / NCB"),
    Everolimus = c(sum(E), sprintf("%.0f [%.0f-%.0f]", median(meta_p$Age[E]), quantile(meta_p$Age[E], .25), quantile(meta_p$Age[E], .75)),
                   pct(meta_p$Sex[E] == "Female"), pct(meta_p$MSKCC[E] == "FAVORABLE"), pct(meta_p$MSKCC[E] == "INTERMEDIATE"),
                   pct(meta_p$MSKCC[E] == "POOR"), pct(meta_p$Site[E] == "Metastasis"),
                   sum(meta_p$PFS_event[E]), medsurv(meta_p$PFS_time[E], meta_p$PFS_event[E]),
                   sum(meta_p$OS_event[E]), medsurv(meta_p$OS_time[E], meta_p$OS_event[E]),
                   sum(meta_p$Response[E] == "Responder", na.rm = TRUE),
                   paste(sum(meta_p$CB[E] == "CB", na.rm = TRUE), "/", sum(meta_p$CB[E] == "NCB", na.rm = TRUE))),
    Nivolumab = c(sum(N), sprintf("%.0f [%.0f-%.0f]", median(meta_p$Age[N]), quantile(meta_p$Age[N], .25), quantile(meta_p$Age[N], .75)),
                  pct(meta_p$Sex[N] == "Female"), pct(meta_p$MSKCC[N] == "FAVORABLE"), pct(meta_p$MSKCC[N] == "INTERMEDIATE"),
                  pct(meta_p$MSKCC[N] == "POOR"), pct(meta_p$Site[N] == "Metastasis"),
                  sum(meta_p$PFS_event[N]), medsurv(meta_p$PFS_time[N], meta_p$PFS_event[N]),
                  sum(meta_p$OS_event[N]), medsurv(meta_p$OS_time[N], meta_p$OS_event[N]),
                  sum(meta_p$Response[N] == "Responder", na.rm = TRUE),
                  paste(sum(meta_p$CB[N] == "CB", na.rm = TRUE), "/", sum(meta_p$CB[N] == "NCB", na.rm = TRUE))),
    p = c(NA, wilcox.test(Age ~ Arm, meta_p)$p.value, fisher.test(table(meta_p$Sex, meta_p$Arm))$p.value,
          rep(fisher.test(table(meta_p$MSKCC, meta_p$Arm))$p.value, 3), fisher.test(table(meta_p$Site, meta_p$Arm))$p.value,
          NA, survdiff(Surv(PFS_time, PFS_event) ~ Arm, meta_p)$pvalue, NA, survdiff(Surv(OS_time, OS_event) ~ Arm, meta_p)$pvalue,
          NA, NA))
  write_csv(bal, file.path(dirs$qc, "baseline_balance_and_events_by_arm_primary.csv"))
  print(bal)
  # KM by arm + Cox HR (Everolimus vs Nivolumab) in the RNA subset
  hr_rows <- list()
  for (ep in surv_endpoints) {
    tcol <- paste0(ep, "_time"); ecol <- paste0(ep, "_event")
    d <- meta_p; d$ArmP <- arm_plot(d$Arm)
    fit <- survfit(as.formula(paste0("Surv(", tcol, ", ", ecol, ") ~ ArmP")), data = d)
    save_plot(function() ggsurvplot(fit, data = d, pval = TRUE, risk.table = TRUE, palette = unname(arm_cols),
                                    legend.labs = c("Everolimus", "Nivolumab"), legend.title = "Arm", xlab = "Months",
                                    title = paste(ep, "by arm - CheckMate 025 RNA subset"), ggtheme = theme_bw(10)),
              file.path(dirs$qc, paste0("KM_", ep, "_by_arm.png")), 7, 7)
    for (adj in c(FALSE, TRUE)) {
      fo <- as.formula(paste0("Surv(", tcol, ", ", ecol, ") ~ Arm", if (adj) paste0(" + ", paste(covars, collapse = " + ")) else ""))
      s <- summary(coxph(fo, data = meta_p))
      hr_rows[[paste(ep, adj)]] <- data.frame(endpoint = ep, adjusted = adj, HR_Everolimus_vs_Nivolumab = s$conf.int["ArmEverolimus", 1],
                                              low = s$conf.int["ArmEverolimus", 3], high = s$conf.int["ArmEverolimus", 4],
                                              p = s$coefficients["ArmEverolimus", 5])
    }
  }
  write_csv(do.call(rbind, hr_rows), file.path(dirs$qc, "Cox_arm_effect_Everolimus_vs_Nivolumab.csv"))
  # sample distributions
  save_plot(function() {
    ids <- rownames(meta_p)[order(meta_p$Arm)]
    qs <- t(apply(expr_f[, ids], 2, quantile, c(0.05, 0.25, 0.5, 0.75, 0.95)))
    d <- data.frame(sample = factor(ids, levels = ids), Arm = arm_plot(meta_p[ids, "Arm"]), qs, check.names = FALSE)
    ggplot(d, aes(sample, `50%`, colour = Arm)) + geom_linerange(aes(ymin = `5%`, ymax = `95%`), alpha = 0.4) +
      geom_point(size = 0.6) + scale_colour_manual(values = arm_cols) +
      labs(title = "Per-sample expression distribution (filtered genes; 5-50-95%)", x = "sample", y = "log2 expression") +
      theme_bw(10) + theme(axis.text.x = element_blank())
  }, file.path(dirs$qc, "sample_expression_distributions.png"), 10, 5)
  # PCA (primary) and all cohorts
  pca_fun <- function(ids, color_by, file, title) {
    x <- expr_f[, ids]; v <- apply(x, 1, var); x <- x[order(-v)[1:min(2000, nrow(x))], ]
    pc <- prcomp(t(x), center = TRUE, scale. = FALSE)
    ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
    d <- data.frame(meta_all[ids, ], PC1 = pc$x[, 1], PC2 = pc$x[, 2], PC3 = pc$x[, 3])
    d$ArmP <- arm_plot(d$Arm)
    save_plot(function() ggplot(d, aes(PC1, PC2, colour = .data[[color_by]], shape = Site)) + geom_point(size = 2, alpha = 0.8) +
                (if (color_by == "ArmP") scale_colour_manual(values = arm_cols, name = "Arm") else NULL) +
                labs(title = title, x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)")) + theme_bw(10),
              file, 8, 6)
    list(pc = pc, ve = ve, d = d)
  }
  pp <- pca_fun(rownames(meta_p), "ArmP", file.path(dirs$qc, "PCA_primary_by_arm.png"),
                "PCA (top 2000 variable genes) - CheckMate 025, coloured by arm")
  pca_fun(rownames(meta_all), "Cohort", file.path(dirs$qc, "PCA_all_cohorts_by_cohort.png"),
          "PCA (top 2000 variable genes) - all RNA samples, coloured by cohort")
  pca_fun(rownames(meta_all), "ArmP", file.path(dirs$qc, "PCA_all_cohorts_by_arm.png"),
          "PCA (top 2000 variable genes) - all RNA samples, coloured by arm")
  pcs <- pp$pc$x[, 1:5]
  pc_test <- data.frame(PC = colnames(pcs), var_explained = pp$ve[1:5],
                        p_wilcox_arm = apply(pcs, 2, function(v) wilcox.test(v ~ meta_p[rownames(pcs), "Arm"])$p.value))
  write_csv(pc_test, file.path(dirs$qc, "PCA_primary_PC_vs_arm_balance_test.csv"))
  write_csv(data.frame(sample = rownames(pcs), Arm = meta_p[rownames(pcs), "Arm"], pcs), file.path(dirs$qc, "PCA_primary_scores.csv"))
})

## ---------------------------------------------------------------------------
## 6. Differential expression (limma), Everolimus - Nivolumab
## ---------------------------------------------------------------------------
run_section("02 DE limma", {
  de <- run_limma(expr_f, meta_p)
  de_unadj <- run_limma(expr_f, meta_p, cv = character(0))
  write_csv(de, file.path(dirs$de, "DE_limma_Everolimus_vs_Nivolumab_adjusted.csv"))
  write_csv(de_unadj, file.path(dirs$de, "DE_limma_Everolimus_vs_Nivolumab_unadjusted.csv"))
  write_csv(de[de$adj.P.Val < fdr_cut, ], file.path(dirs$de, "DE_significant_FDR0.05.csv"))
  # sensitivity: + RNA processing batch proxy (RNA_ID prefix; see 01_QC/RNA_batch_proxy_by_arm.csv)
  de_batch <- run_limma(expr_f, meta_p, cv = c(covars, "RNA_batch"))
  write_csv(de_batch, file.path(dirs$de, "DE_limma_Everolimus_vs_Nivolumab_adjusted_plus_RNAbatch.csv"))
  fits <- list(adjusted = de, unadjusted = de_unadj, adjusted_plus_RNAbatch = de_batch)
  summ <- data.frame(model = names(fits),
                     n_FDR_0.05 = sapply(fits, function(x) sum(x$adj.P.Val < 0.05)),
                     n_FDR_0.05_up_Everolimus = sapply(fits, function(x) sum(x$adj.P.Val < 0.05 & x$logFC > 0)),
                     n_p_0.001 = sapply(fits, function(x) sum(x$P.Value < 0.001)),
                     expected_p_0.001_by_chance = round(nrow(de) * 0.001),
                     cor_t_with_adjusted = sapply(fits, function(x) cor(de$t, x$t[match(de$feature, x$feature)])))
  write_csv(summ, file.path(dirs$de, "DE_summary.csv")); print(summ)
  save_plot(function() ggplot(de, aes(P.Value)) + geom_histogram(bins = 50, boundary = 0, fill = "grey60", colour = "white") +
              labs(title = "p-value histogram (adjusted limma, Everolimus - Nivolumab)",
                   subtitle = "a flat histogram = no more DE than expected by chance (expected for pre-treatment randomised arms)") +
              theme_bw(10), file.path(dirs$de, "DE_pvalue_histogram.png"), 7, 5)
  save_plot(function() ggplot(de, aes(AveExpr, logFC)) + geom_point(size = 0.4, alpha = 0.3) +
              geom_point(data = de[de$adj.P.Val < fdr_cut, ], colour = "red", size = 0.8) + geom_hline(yintercept = 0) +
              labs(title = "MA plot: logFC = Everolimus - Nivolumab", subtitle = "red = FDR < 0.05") + theme_bw(10),
            file.path(dirs$de, "DE_MAplot.png"), 7, 5)
  de_res <<- de
})

## ---------------------------------------------------------------------------
## 7. GSEA on the DE ranking (GO BP, KEGG, Hallmark) + pathview
## ---------------------------------------------------------------------------
run_section("03 GSEA (DE ranking)", {
  gsea_de <<- gsea_run_all(setNames(de_res$t, de_res$feature), setNames(de_res$logFC, de_res$feature),
                           label = "Everolimus_vs_Nivolumab", outdir = dirs$gsea, pathview_ids = pathview_extra)
  ## Robustness check (not in the tutorial): preranked GSEA permutes GENES and ignores the
  ## correlation between genes, so with ~250 samples it can call many sets "significant" even
  ## when the two arms differ only by chance (as expected here: pre-treatment, randomised).
  ## limma::camera is a competitive test that accounts for inter-gene correlation using the
  ## samples (inter.gene.cor = NA: estimated per set, the conservative option); compare its FDRs
  ## with the GSEA FDRs (and with the GSVA results in 05_pathway_scores).
  design <- model.matrix(as.formula(paste("~", paste(c("Arm", covars), collapse = " + "))), data = meta_p)
  idx <- ids2indices(hallmark_list, rownames(expr_f))
  cam <- camera(expr_f[, rownames(meta_p)], idx, design = design,
                contrast = which(colnames(design) == "ArmEverolimus"), inter.gene.cor = NA, trend.var = TRUE)
  cam <- data.frame(set = rownames(cam), cam, row.names = NULL)
  cam$direction_label <- ifelse(cam$Direction == "Up", pos_label, neg_label)
  write_csv(cam, file.path(dirs$gsea, "camera_Hallmark_Everolimus_vs_Nivolumab.csv"))
  gs <- if (!is.null(gsea_de$Hallmark)) as.data.frame(gsea_de$Hallmark) else data.frame(p.adjust = numeric(0))
  msg("   Hallmark FDR<0.05: preranked GSEA = ", sum(gs$p.adjust < fdr_cut), ", camera = ", sum(cam$FDR < fdr_cut),
      "  (camera accounts for inter-gene correlation; trust camera/GSVA for the between-arm question)")
})

## ---------------------------------------------------------------------------
## 8. Gene-level expression comparison between arms
## ---------------------------------------------------------------------------
run_section("04 gene expression comparison", {
  de <- de_res
  de$cls <- ifelse(de$adj.P.Val < fdr_cut & de$logFC > 0, paste0(pos_label, " (FDR<0.05)"),
                   ifelse(de$adj.P.Val < fdr_cut & de$logFC < 0, paste0(neg_label, " (FDR<0.05)"),
                          ifelse(de$P.Value < 0.001, "p < 0.001 (FDR >= 0.05)", "n.s.")))
  cls_cols <- setNames(c("#B2182B", "#2166AC", "orange", "grey70"),
                       c(paste0(pos_label, " (FDR<0.05)"), paste0(neg_label, " (FDR<0.05)"), "p < 0.001 (FDR >= 0.05)", "n.s."))
  save_plot(function() ggplot(de, aes(logFC, -log10(P.Value), colour = cls)) + geom_point(size = 0.8, alpha = 0.7) +
              geom_text_repel(data = head(de, 20), aes(label = feature), size = 3, colour = "black", max.overlaps = 50) +
              geom_vline(xintercept = 0, colour = "grey40") + scale_colour_manual(values = cls_cols, name = NULL) +
              labs(title = "Volcano: Everolimus vs Nivolumab (CheckMate 025, pre-treatment, adjusted limma)",
                   x = "log2FC (Everolimus - Nivolumab)  ->  higher in Everolimus", y = "-log10 p") +
              theme_bw(10) + theme(legend.position = "bottom"),
            file.path(dirs$expr, "volcano_Everolimus_vs_Nivolumab.png"), 9, 8)
  ids <- rownames(meta_p)[order(arm_plot(meta_p$Arm), meta_p$Site)]
  ann <- data.frame(Arm = arm_plot(meta_p[ids, "Arm"]), Site = meta_p[ids, "Site"], MSKCC = meta_p[ids, "MSKCC"], row.names = ids)
  ann_cols <- list(Arm = arm_cols, Site = c(Primary = "#1B9E77", Metastasis = "#E7298A"),
                   MSKCC = c(FAVORABLE = "#FEE0D2", INTERMEDIATE = "#FC9272", POOR = "#DE2D26"))
  top50 <- head(de$feature, 50)
  z <- t(scale(t(expr_f[top50, ids]))); z[z > 3] <- 3; z[z < -3] <- -3
  save_plot(function() pheatmap(z, annotation_col = ann, annotation_colors = ann_cols, cluster_cols = FALSE,
                                show_colnames = FALSE, fontsize_row = 7, gaps_col = sum(ann$Arm == "Everolimus"),
                                main = "Top 50 genes by limma p (z-score) - columns ordered by arm", silent = TRUE),
            file.path(dirs$expr, "heatmap_top50_DE_genes_ordered_by_arm.png"), 11, 9)
  save_plot(function() pheatmap(z, annotation_col = ann, annotation_colors = ann_cols, cluster_cols = TRUE,
                                show_colnames = FALSE, fontsize_row = 7,
                                main = "Top 50 genes by limma p (z-score) - clustered", silent = TRUE),
            file.path(dirs$expr, "heatmap_top50_DE_genes_clustered.png"), 11, 9)
  box_genes <- function(genes, file, title) {
    genes <- genes[genes %in% rownames(expr_f)]
    if (!length(genes)) return(invisible())
    long <- do.call(rbind, lapply(genes, function(g) data.frame(gene = g, value = expr_f[g, rownames(meta_p)], Arm = arm_plot(meta_p$Arm))))
    dd <- de[match(genes, de$feature), ]
    lab <- setNames(sprintf("%s\nlogFC=%.2f p=%.2g FDR=%.2g", dd$feature, dd$logFC, dd$P.Value, dd$adj.P.Val), genes)
    long$gene <- factor(lab[long$gene], levels = lab)
    save_plot(function() ggplot(long, aes(Arm, value, fill = Arm)) + geom_violin(alpha = 0.4, colour = NA) +
                geom_boxplot(width = 0.25, outlier.shape = NA, alpha = 0.8) + geom_jitter(width = 0.15, size = 0.5, alpha = 0.4) +
                facet_wrap(~gene, scales = "free_y", ncol = 4) + scale_fill_manual(values = arm_cols) +
                labs(title = title, x = NULL, y = "log2 expression") + theme_bw(9) + theme(legend.position = "none"),
              file, 12, 3 * ceiling(length(genes) / 4) + 1)
  }
  box_genes(head(de$feature, 12), file.path(dirs$expr, "boxplots_top12_DE_genes.png"),
            "Top 12 genes by limma p: Everolimus vs Nivolumab (pre-treatment)")
  cand <- c("MTOR", "RPTOR", "RICTOR", "TSC1", "TSC2", "PTEN", "PIK3CA", "AKT1", "RPS6KB1", "EIF4EBP1", "HIF1A", "EPAS1",
            "VEGFA", "KDR", "CA9", "CD8A", "CD274", "PDCD1", "CTLA4", "LAG3", "HAVCR2", "GZMB", "IFNG", "CXCL9")
  box_genes(cand, file.path(dirs$expr, "boxplots_candidate_genes_mTOR_angiogenesis_immune.png"),
            "Candidate genes (mTOR pathway = everolimus target; immune checkpoint / T-cell = nivolumab biology)")
  write_csv(de[de$feature %in% cand, ], file.path(dirs$expr, "candidate_genes_limma.csv"))
})

## ---------------------------------------------------------------------------
## 9. Pathway / signature scores compared between arms
## ---------------------------------------------------------------------------
run_section("05 pathway scores", {
  msg("   GSVA Hallmark scores on all RNA samples")
  gpar_ <- gsvaParam(expr_f[, rownames(meta_all)], hallmark_list, kcdf = "Gaussian", minSize = 10, maxSize = 500)
  gsva_h <- tryCatch(gsva(gpar_, verbose = FALSE), error = function(e) gsva(gpar_))
  rownames(gsva_h) <- sub("^HALLMARK_", "", rownames(gsva_h))
  gsva_hallmark <<- gsva_h
  write_csv(data.frame(pathway = rownames(gsva_h), gsva_h, check.names = FALSE), file.path(dirs$path, "GSVA_Hallmark_scores_all_samples.csv"))
  lim <- run_limma(gsva_h, meta_p, trend = FALSE)
  write_csv(lim, file.path(dirs$path, "GSVA_Hallmark_limma_Everolimus_vs_Nivolumab.csv"))
  msg("   Hallmark GSVA scores with FDR < 0.05 between arms: ", sum(lim$adj.P.Val < fdr_cut))
  ids <- rownames(meta_p)[order(arm_plot(meta_p$Arm))]
  ann <- data.frame(Arm = arm_plot(meta_p[ids, "Arm"]), Site = meta_p[ids, "Site"], row.names = ids)
  z <- t(scale(t(gsva_h[, ids])))
  rl <- setNames(paste0(rownames(z), ifelse(lim$adj.P.Val[match(rownames(z), lim$feature)] < fdr_cut, " *", "")), rownames(z))
  rownames(z) <- rl[rownames(z)]
  save_plot(function() pheatmap(z, annotation_col = ann, annotation_colors = list(Arm = arm_cols, Site = c(Primary = "#1B9E77", Metastasis = "#E7298A")),
                                cluster_cols = FALSE, show_colnames = FALSE, fontsize_row = 7, gaps_col = sum(ann$Arm == "Everolimus"),
                                breaks = seq(-3, 3, length.out = 101),
                                main = "GSVA Hallmark scores (z) - columns ordered by arm (* FDR<0.05)", silent = TRUE),
            file.path(dirs$path, "GSVA_Hallmark_heatmap_by_arm.png"), 12, 10)
  save_plot(function() {
    d <- lim; d$feature <- factor(d$feature, levels = d$feature[order(d$t)])
    ggplot(d, aes(t, feature, fill = logFC > 0, alpha = adj.P.Val < fdr_cut)) + geom_col() +
      scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#2166AC"), labels = c(`TRUE` = pos_label, `FALSE` = neg_label), name = NULL) +
      scale_alpha_manual(values = c(`FALSE` = 0.45, `TRUE` = 1), labels = c(`FALSE` = "FDR >= 0.05", `TRUE` = "FDR < 0.05"), name = NULL) +
      labs(title = "Hallmark GSVA scores: limma t (Everolimus - Nivolumab), adjusted", y = NULL) + theme_bw(9)
  }, file.path(dirs$path, "GSVA_Hallmark_t_barplot.png"), 9, 10)
  top9 <- head(lim$feature, 9)
  compare_small(gsva_h[top9, , drop = FALSE], meta_p, "GSVA_Hallmark_top9", dirs$path)
  # authors' ssGSEA (S4) Hallmark scores as cross-check
  if (!is.null(s4$ssgsea)) {
    ss <- as.data.frame(s4$ssgsea); ss <- ss[ss[[1]] == "Hallmark", ]
    ssm <- as.matrix(ss[, -(1:2)]); storage.mode(ssm) <- "double"; rownames(ssm) <- sub("^HALLMARK_", "", ss[[2]])
    ssm <- ssm[, intersect(colnames(ssm), rownames(meta_p))]
    lim2 <- run_limma(ssm, meta_p[colnames(ssm), ], trend = FALSE)
    write_csv(lim2, file.path(dirs$path, "Authors_ssGSEA_Hallmark_limma_Everolimus_vs_Nivolumab.csv"))
    m <- merge(lim[, c("feature", "t")], lim2[, c("feature", "t")], by = "feature", suffixes = c("_GSVA", "_authors_ssGSEA"))
    msg("   correlation of arm t-stats GSVA vs authors' ssGSEA: ", round(cor(m$t_GSVA, m$t_authors_ssGSEA), 2))
  }
  # CIBERSORTx immune fractions
  if (!is.null(s4$cibersort)) {
    cb <- as.data.frame(s4$cibersort); cbm <- as.matrix(cb[, -1]); storage.mode(cbm) <- "double"; rownames(cbm) <- cb[[1]]
    cbm <- cbm[, intersect(colnames(cbm), rownames(meta_p))]
    compare_small(cbm, meta_p[colnames(cbm), ], "CIBERSORTx", dirs$path)
  }
  # authors' module scores (S1)
  if (length(module_cols)) compare_small(t(as.matrix(meta_p[, module_cols])), meta_p, "S1_module_scores", dirs$path)
  # CD8 immunofluorescence (subset with IF)
  if (length(if_cols)) {
    ifm <- t(as.matrix(meta_p[, if_cols])); keep <- colSums(!is.na(ifm)) > 0
    if (sum(keep) >= 20) compare_small(ifm[, keep, drop = FALSE], meta_p[keep, ], "CD8_IF", dirs$path)
  }
  # immune phenotype (IF-based; No_IF excluded)
  ip <- meta_p[!is.na(meta_p$ImmunoPhenotype) & meta_p$ImmunoPhenotype != "No_IF", ]
  if (nrow(ip) >= 10) {
    tb <- table(ip$ImmunoPhenotype, droplevels(ip$Arm))
    ft <- fisher.test(tb)
    write_csv(data.frame(as.data.frame.matrix(tb), phenotype = rownames(tb), fisher_p = ft$p.value),
              file.path(dirs$path, "ImmunoPhenotype_by_arm.csv"))
    save_plot(function() ggplot(data.frame(ip, ArmP = arm_plot(ip$Arm)), aes(ArmP, fill = ImmunoPhenotype)) + geom_bar(position = "fill") +
                labs(title = "CD8 immune phenotype by arm (samples with IF)", subtitle = sprintf("Fisher p = %.2g", ft$p.value),
                     x = NULL, y = "proportion") + theme_bw(10),
              file.path(dirs$path, "ImmunoPhenotype_by_arm.png"), 6, 5)
  }
})

## ---------------------------------------------------------------------------
## 10. Survival: genes (PFS primary, OS)
## ---------------------------------------------------------------------------
run_section("06 survival - genes", {
  Xg <- expr_f[, rownames(meta_p)]
  if (test_mode) Xg <- Xg[order(-apply(Xg, 1, var))[1:300], ]
  surv_genes <<- survival_suite(Xg, meta_p, dirs$sg, feature_type = "gene", do_gsea = TRUE)
})

## ---------------------------------------------------------------------------
## 11. Survival: pathway scores (GSVA Hallmark + authors' module scores)
## ---------------------------------------------------------------------------
run_section("07 survival - pathway scores", {
  Xp <- gsva_hallmark[, rownames(meta_p)]
  if (length(module_cols)) Xp <- rbind(Xp, t(as.matrix(meta_p[, module_cols]))[, rownames(meta_p)])
  write_csv(data.frame(feature = rownames(Xp), source = ifelse(rownames(Xp) %in% module_cols, "S1 module score (authors)", "GSVA Hallmark")),
            file.path(dirs$sp, "features_used.csv"))
  surv_paths <<- survival_suite(Xp, meta_p, dirs$sp, feature_type = "pathway", do_gsea = FALSE)
})

## ---------------------------------------------------------------------------
## 12. Response (brief): clinical benefit CB vs NCB within each arm
##     (CR/PR counts are too small in the everolimus arm for a responder analysis;
##      Braun's CB/NCB definition is used: CB = CR/PR or SD with shrinkage and PFS>6mo,
##      NCB = PD with PFS<3mo; ICB (intermediate) excluded)
## ---------------------------------------------------------------------------
run_section("08 response", {
  resp_counts <- as.data.frame.matrix(table(meta_p$Arm, addNA(meta_p$CB)))
  resp_counts$responders_CRPR <- as.numeric(table(meta_p$Arm, meta_p$Response)[, "Responder"])
  write_csv(data.frame(arm = rownames(resp_counts), resp_counts), file.path(dirs$resp, "response_counts_by_arm.csv"))
  Xp <- gsva_hallmark[, rownames(meta_p)]
  if (length(module_cols)) Xp <- rbind(Xp, t(as.matrix(meta_p[, module_cols]))[, rownames(meta_p)])
  for (arm in c("Everolimus", "Nivolumab")) {
    md <- droplevels(meta_p[meta_p$Arm == arm & !is.na(meta_p$CB), ])
    msg("   ", arm, ": CB = ", sum(md$CB == "CB"), ", NCB = ", sum(md$CB == "NCB"))
    if (min(table(md$CB)) < 8) { message("   too few CB/NCB in ", arm, " - skipped"); next }
    r <- run_limma(expr_f, md, group = "CB", pos = "Higher in CB", neg = "Higher in NCB")
    write_csv(r, file.path(dirs$resp, paste0("limma_CB_vs_NCB_", arm, ".csv")))
    msg("   genes FDR<0.05 CB vs NCB in ", arm, ": ", sum(r$adj.P.Val < fdr_cut))
    save_plot(function() ggplot(r, aes(logFC, -log10(P.Value), colour = adj.P.Val < fdr_cut)) + geom_point(size = 0.7, alpha = 0.6) +
                geom_text_repel(data = head(r, 15), aes(label = feature), size = 3, colour = "black") +
                scale_colour_manual(values = c(`TRUE` = "red", `FALSE` = "grey60"), name = "FDR<0.05") +
                labs(title = paste0(arm, " arm: clinical benefit (CB) vs no benefit (NCB)"), x = "log2FC (CB - NCB)") + theme_bw(10),
              file.path(dirs$resp, paste0("volcano_CB_vs_NCB_", arm, ".png")), 8, 7)
    gsea_run_all(setNames(r$t, r$feature), setNames(r$logFC, r$feature), label = paste0("CB_vs_NCB_", arm),
                 outdir = dir_create(dirs$resp, paste0("GSEA_", arm)), pos = "Higher in CB", neg = "Higher in NCB",
                 collections = "Hallmark")
    cvu <- usable_covars(md, covars)
    lr <- do.call(rbind, lapply(rownames(Xp), function(f) {
      d <- md; d$z <- as.numeric(scale(Xp[f, rownames(md)]))
      fit <- tryCatch(glm(as.formula(paste("CB ~", paste(c("z", cvu), collapse = " + "))), data = d, family = binomial), error = function(e) NULL)
      if (is.null(fit)) return(NULL)
      co <- summary(fit)$coefficients["z", ]
      data.frame(feature = f, OR_perSD = exp(co[1]), low = exp(co[1] - 1.96 * co[2]), high = exp(co[1] + 1.96 * co[2]), p = co[4])
    }))
    lr$FDR <- p.adjust(lr$p, "BH"); lr <- lr[order(lr$p), ]
    write_csv(lr, file.path(dirs$resp, paste0("logistic_CB_pathway_scores_", arm, ".csv")))
    save_plot(function() {
      d <- head(lr, 25); d$lab <- factor(sprintf("%s (FDR %.2g)", d$feature, d$FDR), levels = rev(sprintf("%s (FDR %.2g)", d$feature, d$FDR)))
      ggplot(d, aes(OR_perSD, lab, colour = OR_perSD > 1)) + geom_vline(xintercept = 1, linetype = 2) +
        geom_errorbar(aes(xmin = low, xmax = high), width = 0.25, orientation = "y") + geom_point() + scale_x_log10(breaks = hr_breaks) +
        scale_colour_manual(values = c(`TRUE` = "#1B7837", `FALSE` = "#762A83"), labels = c(`TRUE` = "higher = more benefit", `FALSE` = "higher = less benefit"), name = NULL) +
        labs(title = paste0(arm, ": clinical benefit ~ pathway score (logistic, adjusted)"), x = "OR per 1 SD (95% CI)", y = NULL) +
        theme_bw(9) + theme(legend.position = "bottom")
    }, file.path(dirs$resp, paste0("forest_logistic_CB_pathway_scores_", arm, ".png")), 8, 8)
  }
})

## ---------------------------------------------------------------------------
## 13. Sensitivity: all cohorts with RNA (cohort-adjusted)
## ---------------------------------------------------------------------------
if (run_sensitivity) run_section("09 sensitivity - all cohorts", {
  ms <- meta_all
  ms$MSKCC <- factor(ifelse(is.na(ms$MSKCC), "UNKNOWN", as.character(ms$MSKCC)), levels = c("FAVORABLE", "INTERMEDIATE", "POOR", "UNKNOWN"))
  ms <- droplevels(ms[complete.cases(ms[, covars]), ])
  ms$Cohort <- factor(ms$Cohort)
  write_csv(as.data.frame.matrix(table(ms$Cohort, ms$Arm)), file.path(dirs$sens, "samples_cohort_by_arm.csv"))
  cv_s <- c(covars, "Cohort")
  de_s <- run_limma(expr_f, ms, cv = cv_s)
  write_csv(de_s, file.path(dirs$sens, "DE_limma_all_cohorts_cohort_adjusted.csv"))
  msg("   sensitivity DE FDR<0.05: ", sum(de_s$adj.P.Val < fdr_cut), "; cor(t) with primary = ",
      round(cor(de_s$t, de_res$t[match(de_s$feature, de_res$feature)], use = "complete.obs"), 3))
  gsea_run_all(setNames(de_s$t, de_s$feature), setNames(de_s$logFC, de_s$feature), label = "AllCohorts_Everolimus_vs_Nivolumab",
               outdir = dir_create(dirs$sens, "GSEA"), collections = "Hallmark")
  lim_s <- run_limma(gsva_hallmark[, rownames(ms)], ms, cv = cv_s, trend = FALSE)
  write_csv(lim_s, file.path(dirs$sens, "GSVA_Hallmark_limma_all_cohorts_cohort_adjusted.csv"))
  # nivolumab arm survival using ALL nivolumab samples (stratified by cohort)
  mn <- droplevels(ms[ms$Arm == "Nivolumab", ])
  msg("   nivolumab all cohorts: n = ", nrow(mn), " (", paste(names(table(mn$Cohort)), table(mn$Cohort), collapse = ", "), ")")
  Xg <- expr_f[, rownames(mn)]
  if (test_mode) Xg <- Xg[order(-apply(Xg, 1, var))[1:300], ]
  survival_suite(Xg, mn, dir_create(dirs$sens, "survival_genes_nivolumab_all_cohorts"), feature_type = "gene",
                 strata_var = "Cohort", arms = "Nivolumab", do_interaction = FALSE, do_gsea = FALSE)
  Xp <- gsva_hallmark[, rownames(mn)]
  if (length(module_cols)) Xp <- rbind(Xp, t(as.matrix(mn[, module_cols])))
  survival_suite(Xp, mn, dir_create(dirs$sens, "survival_pathways_nivolumab_all_cohorts"), feature_type = "pathway",
                 strata_var = "Cohort", arms = "Nivolumab", do_interaction = FALSE, do_gsea = FALSE)
})

## ---------------------------------------------------------------------------
## 14. Session info
## ---------------------------------------------------------------------------
writeLines(c(paste("Run finished:", Sys.time()), paste("Expression scale:", scale_note),
             paste("test_mode:", test_mode), "", capture.output(sessionInfo())),
           file.path(out_root, "sessionInfo.txt"))
msg("All done. Results in ", normalizePath(out_root))
