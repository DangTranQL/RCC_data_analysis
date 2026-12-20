###############################################################################
# R_javelin.R
# JAVELIN Renal 101 (avelumab + axitinib vs sunitinib, 1L advanced RCC)
# Baseline tumour RNA-seq: treatment-arm comparison, GSEA, pathway scores and
# PFS biomarkers (per arm + formal gene x treatment interaction).
#
# GSEA workflow follows the clusterProfiler tutorial
#   https://learn.gencore.bio.nyu.edu/transcriptomics/gene_set_enrichment_analysis.html
# (ranked list -> gseGO / gseKEGG -> dotplot, emapplot, cnetplot, ridgeplot,
#  gseaplot, pathview) with the documented deviations listed in section 3.
#
# ---------------------------------------------------------------------------
# INPUTS (same folder as this script)
#   S11_clinical_data.csv        ID, PFS_P (months), PFS_P_CNSR (CDISC: 1 = censored,
#                                0 = progression/death event), AGE, SEX, TRT01P, PDL1FL,
#                                TCGA_cluster (molecular cluster; NOT used as a covariate)
#   S13_Gene_expression_TPM.csv  line 1 = title, line 2 = header; HUGO + 726 samples,
#                                log2 TPM with values < 0.01 floored at 0.01
#   S14_immune_deconvolution.csv CIBERSORT-like LM22 fractions (row_id = sample)
#   S15_pathway_genesets.csv     line 1 = title; then one gene set per line:
#                                name, collection, gene1, gene2, ... (ragged rows!)
#   S16_pathway_scores.csv       pre-computed per-sample scores of the S15 sets
#
# CONTRAST DIRECTION (reversed vs. the old script, as requested)
#   Sunitinib  vs  Avelumab+Axitinib
#   logFC = Sunitinib - Avelumab_Axitinib ; logFC > 0 / NES > 0 / t > 0
#   => HIGHER / ENRICHED IN SUNITINIB-arm tumours.
#   Interaction HR ratio = HR(Sunitinib) / HR(Avelumab+Axitinib).
#
# ANALYSES / OUTPUT  (results_javelin/)
#   01_QC                      cohort summary, covariate balance, PCA, KM by arm
#   02_DE                      limma Sunitinib - Avelumab_Axitinib (adj. age, sex, PD-L1)
#   03_GSEA_treatment          GO BP, KEGG (+pathview), Hallmark, JAVELIN S15 sets
#   04_gene_expression_compare volcano, heatmap, boxplots of top genes
#   05_pathway_expression_compare S16 scores, S14 immune deconvolution, Hallmark GSVA
#   06_PFS_genes               per-arm Cox (top-30 forest per arm, side-by-side),
#                              gene x treatment interaction, KM plots
#   07_PFS_pathways            same for S16, S14 and Hallmark GSVA scores
#   08_PFS_GSEA                survival-ranked GSEA per arm (+ interaction ranking)
#   09_PH_checks               cox.zph on shortlisted models
#
# IMPORTANT CAVEATS
# * Expression is BASELINE (pre-treatment) tumour tissue from a RANDOMIZED trial.
#   Treatment had not been given when the biopsy was taken, so no real
#   expression difference between arms is expected: the arm DE / GSEA / pathway
#   comparisons are effectively a RANDOMIZATION-BALANCE CHECK. Few or zero
#   FDR-significant genes (the old run found 0) and weak GSEA signals are the
#   expected, correct result -- not a failure of the pipeline.
#   NOTE from a test run on these data: 0 genes reach FDR < 0.05, but there are
#   ~2.6x more nominal p < 0.05 genes than expected and many Hallmark / S15 sets
#   (proliferation, MYC/E2F, immune) are shifted "higher in Sunitinib" by GSEA
#   AND by the correlation-adjusted camera test (PC1 also differs slightly,
#   p ~ 0.02). Sample-level QC (median, floor fraction, TPM sums) is balanced.
#   Interpret this as a modest chance imbalance of the RNA-seq subset (or an
#   unrecorded batch/processing difference), NOT a treatment effect.
#   The biologically meaningful question in this design is the PFS part:
#   which baseline features are prognostic within each arm, and which differ in
#   their association between arms (interaction = candidate predictive marker).
# * S11 has PFS only (no ORR / OS). Covariates available: age, sex, PD-L1 status
#   (complete for all 726 RNA-seq patients). No IMDC/MSKCC risk, region or
#   nephrectomy columns exist in S11, so they cannot be adjusted for.
# * Expression is log2 TPM (not counts): limma on log values is used; DESeq2/edgeR
#   count models are NOT appropriate.
###############################################################################

# ============================ 0. Settings ====================================
test_mode    <- FALSE   # TRUE = quick debug run (per-gene Cox limited to n_test_genes)
n_test_genes <- 300
fdr_cut      <- 0.05
top_n_forest <- 30
set.seed(1234)

# Working directory: folder of this script when run in RStudio
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
  if (nzchar(p)) setwd(dirname(p))
}
# setwd("c:/Users/qt49/Downloads/R_claude/javelin")

# Input / output folders (environment variables only used for headless test runs)
data_dir <- Sys.getenv("JAVELIN_DATA_DIR", unset = ".")
out_dir  <- Sys.getenv("JAVELIN_OUT_DIR",  unset = "results_javelin")

# ============================ 0b. Packages ===================================
cran_pkgs <- c("ggplot2", "ggrepel", "pheatmap", "survival", "survminer", "data.table",
               "dplyr", "patchwork", "ggridges", "msigdbr", "BiocManager",
               "litedown")   # litedown: needed by markdown/gridtext when survminer draws text
bioc_pkgs <- c("limma", "clusterProfiler", "enrichplot", "org.Hs.eg.db", "GSVA",
               "DOSE", "pathview")
repos <- getOption("repos")
if (is.null(repos) || is.na(repos["CRAN"]) || repos["CRAN"] == "@CRAN@")
  options(repos = c(CRAN = "https://cloud.r-project.org"))
for (p in cran_pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
for (p in bioc_pkgs) if (!requireNamespace(p, quietly = TRUE))
  BiocManager::install(p, ask = FALSE, update = FALSE)

suppressPackageStartupMessages({
  library(limma); library(clusterProfiler); library(enrichplot); library(org.Hs.eg.db)
  library(msigdbr); library(GSVA); library(survival); library(survminer)
  library(ggplot2); library(ggrepel); library(pheatmap); library(dplyr)
  library(patchwork); library(data.table)
  library(pathview)   # must be attached: pathview() needs its internal data (bods)
})
options(stringsAsFactors = FALSE)

dirs <- c(qc = "01_QC", de = "02_DE", gsea = "03_GSEA_treatment",
          gene_cmp = "04_gene_expression_compare",
          path_cmp = "05_pathway_expression_compare",
          pfs_gene = "06_PFS_genes", pfs_path = "07_PFS_pathways",
          pfs_gsea = "08_PFS_GSEA", ph = "09_PH_checks")
dirs <- vapply(dirs, function(d) file.path(out_dir, d), character(1))
for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# Labels for the two arms (first-named = numerator)
ARM1 <- "Sunitinib"; ARM2 <- "Avelumab_Axitinib"
LAB1 <- "Sunitinib"; LAB2 <- "Avelumab+Axitinib"
arm_cols <- c(Sunitinib = "#D55E00", Avelumab_Axitinib = "#0072B2")

# ============================ Helpers ========================================
msg <- function(...) message(format(Sys.time(), "%H:%M:%S"), "  ", ...)

save_gg <- function(p, file, width = 8, height = 6) {
  tryCatch({
    ggsave(file, p, width = width, height = height, dpi = 300, limitsize = FALSE, bg = "white")
    invisible(TRUE)
  }, error = function(e) {
    message("   [plot skipped] ", basename(file), ": ", conditionMessage(e)); invisible(FALSE)
  })
}
# For base / grid / survminer plots: safe_png("file.png", { print(...) })
safe_png <- function(file, code, width = 8, height = 6) {
  png(file, width = width, height = height, units = "in", res = 300)
  ok <- tryCatch({ force(code); TRUE }, error = function(e) {
    message("   [plot skipped] ", basename(file), ": ", conditionMessage(e)); FALSE })
  dev.off()
  if (!ok && file.exists(file)) unlink(file)
  invisible(ok)
}
# Run a whole block; report but do not stop on error
safe_run <- function(label, code) {
  tryCatch(force(code), error = function(e) {
    message("!! [", label, "] failed: ", conditionMessage(e)); NULL })
}
wcsv <- function(x, file) write.csv(x, file, row.names = FALSE)
# KM drawing: survminer::ggsurvplot with risk table + log-rank p; falls back to
# base graphics if survminer fails (e.g. a broken markdown/litedown install).
draw_km <- function(fit, d, labs, cols, title, subtitle = NULL, show_p = TRUE) {
  ok <- tryCatch({
    print(ggsurvplot(fit, data = d, risk.table = TRUE, pval = show_p, palette = cols,
                     legend.labs = labs, xlab = "Months", ylab = "PFS probability",
                     risk.table.height = 0.28, title = title, subtitle = subtitle,
                     legend.title = "", font.title = 12, font.subtitle = 8, font.legend = 9))
    TRUE
  }, error = function(e) { message("   ggsurvplot failed (", conditionMessage(e), "); base KM used"); FALSE })
  if (!ok) {
    grid::grid.newpage(); plot.new()
    plot(fit, col = cols, lwd = 2, xlab = "Months", ylab = "PFS probability", main = title)
    lr <- survdiff(as.formula(fit$call$formula), data = d)
    p <- pchisq(lr$chisq, length(lr$n) - 1, lower.tail = FALSE)
    legend("topright", legend = paste0(labs, " (n=", fit$n, ")"), col = cols, lwd = 2, bty = "n")
    mtext(paste0(if (!is.null(subtitle)) paste0(subtitle, "\n") else "",
                 if (show_p) paste("log-rank p =", formatC(p, format = "g", digits = 2)) else ""),
          side = 3, line = 0.2, cex = 0.7)
  }
}
fmt_p <- function(p) ifelse(is.na(p), "NA", formatC(p, format = "g", digits = 2))
safe_name <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", x)

# ============================ 1. Load & align data ===========================
msg("1. Loading data")
expr_dt <- data.table::fread(file.path(data_dir, "S13_Gene_expression_TPM.csv"),
                             skip = 1, header = TRUE, check.names = FALSE)
stopifnot("HUGO" %in% names(expr_dt))
symbols <- trimws(as.character(expr_dt$HUGO))
expr_all <- as.matrix(expr_dt[, -"HUGO"])
storage.mode(expr_all) <- "double"
rownames(expr_all) <- symbols
rm(expr_dt); invisible(gc())
expr_all <- expr_all[!is.na(symbols) & nzchar(symbols), , drop = FALSE]
expr_all <- limma::avereps(expr_all, ID = rownames(expr_all))   # 2 duplicated symbols
expr_all <- expr_all[rowSums(!is.finite(expr_all)) == 0, , drop = FALSE]

clin <- read.csv(file.path(data_dir, "S11_clinical_data.csv"), check.names = FALSE)
clin$ID <- as.character(clin$ID)
clin <- clin[clin$ID %in% colnames(expr_all), , drop = FALSE]
clin$PFS_time  <- as.numeric(clin$PFS_P)                 # months
clin$PFS_event <- 1 - as.numeric(clin$PFS_P_CNSR)        # CNSR 1 = censored -> event 0
clin$AGE <- as.numeric(clin$AGE)
clin$arm <- ifelse(clin$TRT01P == "Sunitinib", ARM1,
                   ifelse(clin$TRT01P == "Avelumab+Axitinib", ARM2, NA))
clin$arm    <- factor(clin$arm, levels = c(ARM1, ARM2))
clin$SEX    <- factor(clin$SEX, levels = c("F", "M"))
clin$PDL1FL <- factor(clin$PDL1FL, levels = c("N", "Y"))
covars <- c("AGE", "SEX", "PDL1FL")
keep <- complete.cases(clin[, c("PFS_time", "PFS_event", "arm", covars)]) &
        clin$PFS_time > 0 & clin$PFS_event %in% c(0, 1)
msg("   dropped ", sum(!keep), " samples with missing outcome / covariates")
clin <- clin[keep, , drop = FALSE]
clin <- clin[order(clin$arm, clin$ID), , drop = FALSE]
rownames(clin) <- clin$ID
expr_all <- expr_all[, clin$ID, drop = FALSE]
stopifnot(identical(colnames(expr_all), clin$ID))

# Expression filter (documented): floored log2 TPM makes very-low genes mostly
# constant 0.01; keep genes with mean log2TPM >= 1 and SD >= 0.2 (~15k genes).
# The same gene universe is used for limma, GSEA, GSVA and Cox.
g_mean <- rowMeans(expr_all); g_sd <- apply(expr_all, 1, sd)
expr <- expr_all[g_mean >= 1 & g_sd >= 0.2, , drop = FALSE]
msg("   genes: ", nrow(expr_all), " total, ", nrow(expr), " after expression filter; samples: ",
    ncol(expr))

# Other feature tables
read_scores <- function(f) {
  d <- read.csv(file.path(data_dir, f), check.names = FALSE)
  d <- d[!duplicated(d$row_id), , drop = FALSE]
  m <- as.matrix(d[, setdiff(names(d), "row_id"), drop = FALSE]); storage.mode(m) <- "double"
  rownames(m) <- d$row_id
  m <- t(m)                                   # features x samples
  out <- matrix(NA_real_, nrow(m), nrow(clin), dimnames = list(rownames(m), clin$ID))
  common <- intersect(clin$ID, colnames(m)); out[, common] <- m[, common]
  out
}
s16 <- read_scores("S16_pathway_scores.csv")
s14 <- read_scores("S14_immune_deconvolution.csv")
msg("   S16 scores: ", nrow(s16), " features, ", sum(colSums(!is.na(s16)) > 0), " samples matched")
msg("   S14 immune: ", nrow(s14), " features, ", sum(colSums(!is.na(s14)) > 0), " samples matched")

# S15 gene sets. BUG in old script: read.csv(header=FALSE, fill=TRUE) fixes the
# number of columns from the first 5 lines (217), so longer rows (c2, c3, c5,
# c7, c8, c9 with up to 683 genes) were WRAPPED into extra bogus "gene sets"
# named after genes (LGALS2, LRRC17, GAL, ...) and the real sets truncated.
# Parse line by line instead.
s15_lines <- readLines(file.path(data_dir, "S15_pathway_genesets.csv"), warn = FALSE)[-1]
s15_lines <- s15_lines[nzchar(trimws(s15_lines))]
s15_list <- lapply(strsplit(s15_lines, ","), function(v) {
  v <- trimws(gsub('"', "", v)); g <- unique(v[-(1:2)]); g[nzchar(g)] })
names(s15_list) <- vapply(strsplit(s15_lines, ","), function(v) trimws(gsub('"', "", v[1])), "")
s15_t2g <- data.frame(term = rep(names(s15_list), lengths(s15_list)), gene = unlist(s15_list))
msg("   S15 gene sets parsed: ", length(s15_list), " sets (sizes ",
    min(lengths(s15_list)), "-", max(lengths(s15_list)), ")")
wcsv(data.frame(gene_set = names(s15_list), n_genes = lengths(s15_list),
                n_in_filtered_expr = vapply(s15_list, function(g) sum(g %in% rownames(expr)), 1L)),
     file.path(dirs["qc"], "S15_geneset_sizes.csv"))

# MSigDB (msigdbr >= 10 uses collection/subcollection; older uses category/subcategory)
get_msig <- function(collection, subcollection = NULL) {
  out <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = collection,
                                   subcollection = subcollection), error = function(e) NULL)
  if (is.null(out) || nrow(out) == 0)
    out <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", category = collection,
                                     subcategory = subcollection), error = function(e) NULL)
  if (!is.null(out) && !"ncbi_gene" %in% names(out) && "entrez_gene" %in% names(out))
    out$ncbi_gene <- out$entrez_gene
  out
}
hall <- get_msig("H")
hall_t2g <- unique(data.frame(term = hall$gs_name, gene = hall$gene_symbol))
hall_list <- split(hall_t2g$gene, hall_t2g$term)
msg("   Hallmark sets: ", length(hall_list))

# ============================ 1b. QC ==========================================
msg("1b. QC")
safe_run("QC", {
  qc <- do.call(rbind, lapply(levels(clin$arm), function(a) {
    d <- clin[clin$arm == a, ]
    km <- survfit(Surv(PFS_time, PFS_event) ~ 1, data = d)
    data.frame(arm = a, n = nrow(d), PFS_events = sum(d$PFS_event),
               censored = sum(d$PFS_event == 0),
               median_PFS_months = unname(summary(km)$table["median"]),
               median_age = median(d$AGE), pct_male = round(100 * mean(d$SEX == "M"), 1),
               pct_PDL1_pos = round(100 * mean(d$PDL1FL == "Y"), 1))
  }))
  qc <- rbind(qc, data.frame(arm = "Total", n = nrow(clin), PFS_events = sum(clin$PFS_event),
                             censored = sum(clin$PFS_event == 0), median_PFS_months = NA,
                             median_age = median(clin$AGE),
                             pct_male = round(100 * mean(clin$SEX == "M"), 1),
                             pct_PDL1_pos = round(100 * mean(clin$PDL1FL == "Y"), 1)))
  print(qc)
  wcsv(qc, file.path(dirs["qc"], "cohort_summary_by_arm.csv"))
  wcsv(data.frame(metric = c("genes_total", "genes_after_filter", "samples"),
                  value = c(nrow(expr_all), nrow(expr), ncol(expr))),
       file.path(dirs["qc"], "dataset_dimensions.csv"))
  # Randomization balance of covariates
  bal <- data.frame(
    covariate = c("AGE (Wilcoxon)", "SEX (chi-square)", "PDL1FL (chi-square)"),
    p = c(wilcox.test(AGE ~ arm, data = clin)$p.value,
          chisq.test(table(clin$arm, clin$SEX))$p.value,
          chisq.test(table(clin$arm, clin$PDL1FL))$p.value))
  wcsv(bal, file.path(dirs["qc"], "covariate_balance_between_arms.csv"))

  # PCA on top-2000 variable genes
  vg <- head(order(apply(expr, 1, var), decreasing = TRUE), 2000)
  pc <- prcomp(t(expr[vg, ]), center = TRUE, scale. = TRUE)
  ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  pcd <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2], PC3 = pc$x[, 3], clin)
  wcsv(cbind(ID = rownames(pc$x), as.data.frame(pc$x[, 1:10])), file.path(dirs["qc"], "PCA_scores.csv"))
  p1 <- ggplot(pcd, aes(PC1, PC2, colour = arm)) + geom_point(alpha = 0.7, size = 1.6) +
    stat_ellipse(linewidth = 0.6) + scale_colour_manual(values = arm_cols) +
    labs(title = "PCA (top 2000 variable genes), baseline tumour RNA-seq",
         x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)"), colour = "Arm") +
    theme_bw()
  p2 <- p1 + aes(PC1, PC3) + labs(y = paste0("PC3 (", ve[3], "%)"), title = NULL)
  save_gg(p1 + p2 + plot_layout(guides = "collect"), file.path(dirs["qc"], "PCA_by_arm.png"), 13, 5.5)
  wcsv(data.frame(PC = paste0("PC", 1:10),
                  p_arm = sapply(1:10, function(i) wilcox.test(pc$x[, i] ~ clin$arm)$p.value)),
       file.path(dirs["qc"], "PCA_PC_vs_arm_wilcoxon.csv"))

  # KM by arm (overall treatment effect in the RNA-seq subset)
  cx <- coxph(Surv(PFS_time, PFS_event) ~ arm + AGE + SEX + PDL1FL, data = clin)
  s <- summary(cx)
  hr_txt <- sprintf("Adj. HR Avelumab+Axitinib vs Sunitinib = %.2f (%.2f-%.2f), p = %s",
                    s$conf.int[paste0("arm", ARM2), 1], s$conf.int[paste0("arm", ARM2), 3],
                    s$conf.int[paste0("arm", ARM2), 4], fmt_p(s$coefficients[paste0("arm", ARM2), 5]))
  capture.output(print(s), file = file.path(dirs["qc"], "Cox_PFS_by_arm.txt"))
  kmf <- survfit(Surv(PFS_time, PFS_event) ~ arm, data = clin)
  safe_png(file.path(dirs["qc"], "KM_PFS_by_arm.png"),
           draw_km(kmf, clin, c(LAB1, LAB2), unname(arm_cols), "PFS by arm (RNA-seq subset)", hr_txt),
           8, 7)
})

# ============================ 2. Differential expression =====================
# limma on log2TPM, adjusted for age, sex, PD-L1. Contrast Sunitinib - Avelumab_Axitinib.
# trend = TRUE accounts for the mean-variance trend of log-TPM data; robust = TRUE
# down-weights outlier genes in the empirical Bayes prior.
msg("2. limma DE: ", ARM1, " - ", ARM2)
design <- model.matrix(~ 0 + arm + AGE + SEX + PDL1FL, data = clin)
colnames(design) <- make.names(colnames(design))
cm <- makeContrasts(Sun_vs_AveAxi = armSunitinib - armAvelumab_Axitinib, levels = design)
limma_scores <- function(mat, design, cm) {
  fit <- lmFit(mat, design)
  fit <- eBayes(contrasts.fit(fit, cm), trend = TRUE, robust = TRUE)
  tt <- topTable(fit, coef = 1, number = Inf, adjust.method = "BH", sort.by = "P")
  data.frame(feature = rownames(tt), tt, check.names = FALSE)
}
de <- limma_scores(expr, design, cm)
names(de)[1] <- "gene"
de$direction <- ifelse(de$logFC > 0, paste("Higher in", LAB1), paste("Higher in", LAB2))
wcsv(de, file.path(dirs["de"], "limma_Sunitinib_vs_AveAxi_all_genes.csv"))
wcsv(de[de$adj.P.Val < fdr_cut, ], file.path(dirs["de"], "limma_Sunitinib_vs_AveAxi_FDR05.csv"))
de_sum <- data.frame(n_genes = nrow(de), FDR05 = sum(de$adj.P.Val < fdr_cut),
                     FDR05_up_Sunitinib = sum(de$adj.P.Val < fdr_cut & de$logFC > 0),
                     FDR05_up_AveAxi = sum(de$adj.P.Val < fdr_cut & de$logFC < 0),
                     nominal_p05 = sum(de$P.Value < 0.05),
                     expected_nominal_p05_under_null = round(0.05 * nrow(de)))
print(de_sum); wcsv(de_sum, file.path(dirs["de"], "limma_summary.csv"))
safe_png(file.path(dirs["de"], "pvalue_histogram.png"), {
  hist(de$P.Value, breaks = 50, col = "grey70", main = "limma p-values (uniform = no arm difference)",
       xlab = "P value")
}, 7, 5)

# ============================ 3. GSEA machinery ===============================
# Deviations from the tutorial (deliberate):
#  * Ranking metric = limma moderated t (accounts for variance) instead of raw log2FC;
#    log2FC is still used to colour genes in cnetplot / heatplot / pathview.
#  * pAdjustMethod = "BH" (tutorial uses "none", invalid with thousands of terms).
#    All terms are stored (pvalueCutoff = 1); plots show FDR < 0.05 terms, or the
#    top terms by nominal p if none pass (stated in the plot title).
#  * nPerm is deprecated: default multilevel method with eps = 0 and seed = TRUE.
#  * GO BP via gseGO, KEGG via gseKEGG (needs internet; falls back to MSigDB KEGG),
#    MSigDB Hallmark and the JAVELIN S15 sets via GSEA(TERM2GENE = ...).
#  * maxGSSize = 1000 for S15 sets so the large WGCNA modules (up to 683 genes)
#    are tested (the old script used 500 and silently dropped them).
sym2ent <- function(stat) {
  m <- suppressWarnings(bitr(names(stat), fromType = "SYMBOL", toType = "ENTREZID",
                             OrgDb = org.Hs.eg.db))
  m <- m[!duplicated(m$SYMBOL), ]
  m$stat <- stat[m$SYMBOL]
  m <- m[order(-abs(m$stat)), ]; m <- m[!duplicated(m$ENTREZID), ]
  setNames(m$stat, m$ENTREZID)
}
prep_ranks <- function(stat) {
  stat <- stat[is.finite(stat) & !is.na(names(stat)) & nzchar(names(stat))]
  stat <- stat[!duplicated(names(stat))]
  sort(stat, decreasing = TRUE)
}

kegg_msig_t2g <- function() {
  k <- get_msig("C2", "CP:KEGG_LEGACY")
  if (is.null(k) || nrow(k) == 0) k <- get_msig("C2", "CP:KEGG")
  if (is.null(k) || nrow(k) == 0) return(NULL)
  id <- ifelse(grepl("^hsa[0-9]+$", k$gs_exact_source), k$gs_exact_source, k$gs_name)
  list(t2g = unique(data.frame(term = id, gene = as.character(k$ncbi_gene))),
       t2n = unique(data.frame(term = id, name = k$gs_name)))
}
kegg_fallback <- NULL

run_one_gsea <- function(collection, ranks_sym, ranks_ent) {
  common <- list(pvalueCutoff = 1, pAdjustMethod = "BH", eps = 0, seed = TRUE, verbose = FALSE)
  res <- switch(collection,
    HALLMARK = do.call(GSEA, c(list(geneList = ranks_sym, TERM2GENE = hall_t2g,
                                    minGSSize = 10, maxGSSize = 500), common)),
    JAVELIN_S15 = do.call(GSEA, c(list(geneList = ranks_sym, TERM2GENE = s15_t2g,
                                       minGSSize = 5, maxGSSize = 1000), common)),
    GO_BP = do.call(gseGO, c(list(geneList = ranks_ent, OrgDb = org.Hs.eg.db, ont = "BP",
                                  keyType = "ENTREZID", minGSSize = 10, maxGSSize = 500), common)),
    KEGG = {
      k <- tryCatch(do.call(gseKEGG, c(list(geneList = ranks_ent, organism = "hsa",
                                            keyType = "ncbi-geneid", minGSSize = 10,
                                            maxGSSize = 500), common)),
                    error = function(e) { message("   gseKEGG failed (", conditionMessage(e),
                                                  ") -> MSigDB KEGG fallback"); NULL })
      if (is.null(k)) {
        if (is.null(kegg_fallback)) kegg_fallback <<- kegg_msig_t2g()
        k <- do.call(GSEA, c(list(geneList = ranks_ent, TERM2GENE = kegg_fallback$t2g,
                                  TERM2NAME = kegg_fallback$t2n, minGSSize = 10,
                                  maxGSSize = 500), common))
      }
      k
    })
  if (!is.null(res) && collection %in% c("GO_BP", "KEGG"))
    res <- setReadable(res, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  res
}

# Plot one GSEA result (dotplot, emapplot, cnetplot, ridgeplot, gseaplot2, heatplot, pathview)
plot_gsea <- function(gs, collection, tag, outdir, fc_sym, fc_ent, pos_lab, neg_lab,
                      n_show = 20, do_pathview = TRUE) {
  df <- as.data.frame(gs)
  if (nrow(df) == 0) { message("   ", tag, " ", collection, ": no terms"); return(invisible()) }
  n_sig <- sum(df$p.adjust < fdr_cut)
  gp <- gs
  if (n_sig > 0) {
    gp@result <- df[df$p.adjust < fdr_cut, ]
    note <- sprintf("%d term(s) FDR<%.2g", n_sig, fdr_cut)
  } else {
    gp@result <- head(df[order(df$pvalue), ], n_show)
    note <- sprintf("no term FDR<%.2g; top %d by nominal p shown", fdr_cut, nrow(gp@result))
  }
  fc <- if (collection %in% c("GO_BP", "KEGG")) fc_ent else fc_sym
  ttl <- paste0(tag, " - ", collection)
  sub <- paste0("NES>0: ", pos_lab, " | NES<0: ", neg_lab, " | ", note)
  f <- function(x) file.path(outdir, paste0(safe_name(tag), "_", collection, "_", x, ".png"))
  nr <- nrow(gp@result)

  save_gg(dotplot(gp, showCategory = 10, split = ".sign") + facet_grid(. ~ .sign) +
            labs(title = ttl, subtitle = sub) + theme(plot.subtitle = element_text(size = 8)),
          f("dotplot"), 11, 8)
  if (nr >= 2) {
    gpt <- tryCatch(pairwise_termsim(gp), error = function(e) NULL)
    if (!is.null(gpt)) {
      # node colour = NES (red = enriched in first-named group / positive, blue = negative)
      pe <- tryCatch(emapplot(gpt, showCategory = min(30, nr), color = "NES") +
                       scale_colour_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B", name = "NES") +
                       scale_fill_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B", name = "NES"),
                     error = function(e) emapplot(gpt, showCategory = min(30, nr)))
      save_gg(pe + labs(title = paste(ttl, "enrichment map"), subtitle = sub), f("emapplot"), 11, 9)
    }
  }
  save_gg(cnetplot(gp, showCategory = min(3, nr), foldChange = fc, node_label = "all") +
            labs(title = paste(ttl, "gene-concept network (top 3)"), subtitle = sub),
          f("cnetplot_top3"), 12, 10)
  save_gg(cnetplot(gp, showCategory = min(6, nr), foldChange = fc, node_label = "category") +
            labs(title = paste(ttl, "gene-concept network (top 6, category labels)"), subtitle = sub),
          f("cnetplot_top6"), 12, 10)
  save_gg(ridgeplot(gp, showCategory = min(20, nr)) + labs(title = ttl, subtitle = sub, x = "ranking statistic") +
            theme(plot.subtitle = element_text(size = 8)), f("ridgeplot"), 10, 9)
  save_gg(heatplot(gp, showCategory = min(5, nr), foldChange = fc) + labs(title = ttl),
          f("heatplot"), 16, 4)
  # gseaplot2 for top up / top down terms
  up <- gp@result[gp@result$NES > 0, ]; dn <- gp@result[gp@result$NES < 0, ]
  up <- up[order(up$pvalue), ]; dn <- dn[order(dn$pvalue), ]
  for (i in seq_len(min(3, nrow(up))))
    save_gg(gseaplot2(gs, geneSetID = up$ID[i], title = paste0(up$Description[i], " (", pos_lab, ")"),
                      pvalue_table = TRUE), f(paste0("gseaplot_up", i)), 9, 7)
  for (i in seq_len(min(3, nrow(dn))))
    save_gg(gseaplot2(gs, geneSetID = dn$ID[i], title = paste0(dn$Description[i], " (", neg_lab, ")"),
                      pvalue_table = TRUE), f(paste0("gseaplot_down", i)), 9, 7)
  # tutorial-style gseaplot of the top term
  save_gg(gseaplot(gs, by = "all", geneSetID = gp@result$ID[1], title = gp@result$Description[1]),
          f("gseaplot_tutorial_top1"), 9, 7)

  # pathview for top KEGG pathways (needs internet; writes into cwd)
  if (do_pathview && collection == "KEGG") {
    ids <- head(gp@result$ID[grepl("^hsa[0-9]+$", gp@result$ID)], 3)
    if (length(ids)) {
      pv_dir <- file.path(outdir, paste0(safe_name(tag), "_pathview"))
      dir.create(pv_dir, showWarnings = FALSE)
      old <- getwd(); setwd(pv_dir)
      lim <- max(abs(fc_ent), na.rm = TRUE)
      for (id in ids) tryCatch(
        suppressMessages(pathview::pathview(gene.data = fc_ent, pathway.id = sub("^hsa", "", id),
                                            species = "hsa", out.suffix = safe_name(tag),
                                            limit = list(gene = lim, cpd = 1))),
        error = function(e) message("   pathview ", id, " failed: ", conditionMessage(e)))
      setwd(old)
    }
  }
  invisible()
}

# Full GSEA suite on one ranking
run_gsea_suite <- function(stat, fc, tag, outdir, pos_lab, neg_lab,
                           collections = c("HALLMARK", "JAVELIN_S15", "GO_BP", "KEGG"),
                           do_pathview = TRUE) {
  ranks_sym <- prep_ranks(stat)
  ranks_ent <- sort(sym2ent(ranks_sym), decreasing = TRUE)
  fc_sym <- fc[names(ranks_sym)]
  fc_ent <- sym2ent(fc_sym)
  summ <- list()
  for (co in collections) {
    msg("   GSEA ", tag, " / ", co)
    gs <- safe_run(paste(tag, co), run_one_gsea(co, ranks_sym, ranks_ent))
    if (is.null(gs)) next
    saveRDS(gs, file.path(outdir, paste0(safe_name(tag), "_", co, ".rds")))
    df <- as.data.frame(gs)
    if (nrow(df)) df$direction <- ifelse(df$NES > 0, pos_lab, neg_lab)
    wcsv(df, file.path(outdir, paste0(safe_name(tag), "_", co, ".csv")))
    summ[[co]] <- data.frame(ranking = tag, collection = co, n_tested = nrow(df),
                             n_FDR05 = sum(df$p.adjust < fdr_cut),
                             n_FDR05_pos = sum(df$p.adjust < fdr_cut & df$NES > 0),
                             n_FDR05_neg = sum(df$p.adjust < fdr_cut & df$NES < 0))
    safe_run(paste("plots", tag, co),
             plot_gsea(gs, co, tag, outdir, fc_sym, fc_ent, pos_lab, neg_lab,
                       do_pathview = do_pathview))
  }
  do.call(rbind, summ)
}

# ============================ 3b. GSEA: treatment arms =======================
msg("3. GSEA on limma t (", ARM1, " - ", ARM2, ")")
gsea_trt_summary <- safe_run("GSEA treatment", run_gsea_suite(
  stat = setNames(de$t, de$gene), fc = setNames(de$logFC, de$gene),
  tag = "Sun_vs_AveAxi", outdir = dirs["gsea"],
  pos_lab = paste("enriched in", LAB1), neg_lab = paste("enriched in", LAB2)))
if (!is.null(gsea_trt_summary)) {
  print(gsea_trt_summary); wcsv(gsea_trt_summary, file.path(dirs["gsea"], "GSEA_summary.csv"))
}

# Sensitivity check: limma::camera. Pre-ranked GSEA p-values come from gene-set
# permutation, which ignores inter-gene correlation; with ~700 samples even a tiny
# coherent shift then yields very small p-values. camera (same design/contrast)
# adjusts for inter-gene correlation and is the more conservative competitive test.
# If GSEA is "significant" but camera is not, treat the GSEA hit as weak.
safe_run("camera", {
  cam <- do.call(rbind, Map(function(gl, nm) {
    idx <- ids2indices(gl, rownames(expr), remove.empty = TRUE)
    idx <- idx[lengths(idx) >= 5]
    r <- camera(expr, idx, design = design, contrast = cm[, 1], trend.var = TRUE)
    data.frame(collection = nm, gene_set = rownames(r), r, row.names = NULL)
  }, list(hall_list, s15_list), c("HALLMARK", "JAVELIN_S15")))
  cam$Direction <- ifelse(cam$Direction == "Up", paste("Higher in", LAB1), paste("Higher in", LAB2))
  wcsv(cam, file.path(dirs["gsea"], "camera_Sun_vs_AveAxi_Hallmark_S15.csv"))
  msg("   camera: ", sum(cam$FDR < fdr_cut), " of ", nrow(cam), " sets FDR<0.05 (correlation-adjusted)")
})

# ============================ 4. Gene expression comparison ==================
msg("4. Gene-level comparison plots")
arm_ann <- data.frame(Arm = clin$arm, PDL1 = clin$PDL1FL, Sex = clin$SEX, row.names = clin$ID)
ann_cols <- list(Arm = arm_cols, PDL1 = c(N = "grey85", Y = "grey30"),
                 Sex = c(F = "#CC79A7", M = "#009E73"))

plot_heat <- function(mat, file, title, cluster_rows = TRUE, fontsize_row = 7, height = 10) {
  z <- t(scale(t(mat))); z[z > 3] <- 3; z[z < -3] <- -3
  z[!is.finite(z)] <- NA
  safe_png(file, {
    pheatmap(z, cluster_cols = FALSE, cluster_rows = cluster_rows, show_colnames = FALSE,
             annotation_col = arm_ann, annotation_colors = ann_cols, gaps_col = sum(clin$arm == ARM1),
             color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(101),
             breaks = seq(-3, 3, length.out = 102), fontsize_row = fontsize_row,
             main = title, na_col = "grey90", silent = FALSE)
  }, 11, height)
}
plot_box <- function(mat, feats, stats_df, file, title, ylab, ncol = 4) {
  feats <- feats[feats %in% rownames(mat)]
  if (!length(feats)) return(invisible())
  long <- do.call(rbind, lapply(feats, function(g) data.frame(
    feature = g, value = mat[g, ], arm = clin$arm)))
  lab <- stats_df[match(feats, stats_df$feature), ]
  long$feature <- factor(long$feature, levels = feats,
                         labels = paste0(feats, "\nlogFC=", sprintf("%.2f", lab$logFC),
                                         ", p=", fmt_p(lab$P.Value), ", FDR=", fmt_p(lab$adj.P.Val)))
  p <- ggplot(long[is.finite(long$value), ], aes(arm, value, fill = arm)) +
    geom_violin(alpha = 0.35, colour = NA) + geom_boxplot(width = 0.25, outlier.shape = NA) +
    geom_jitter(width = 0.12, size = 0.4, alpha = 0.35) +
    facet_wrap(~ feature, scales = "free_y", ncol = ncol) +
    scale_fill_manual(values = arm_cols) + scale_x_discrete(labels = c(LAB1, LAB2)) +
    labs(title = title, subtitle = paste("logFC =", LAB1, "-", LAB2, "(limma, adj. age/sex/PD-L1)"),
         x = NULL, y = ylab) + theme_bw() +
    theme(legend.position = "none", strip.text = element_text(size = 7))
  save_gg(p, file, 3.2 * ncol, 2.8 * ceiling(length(feats) / ncol) + 1)
}

safe_run("gene comparison", {
  vd <- de
  vd$neglogp <- -log10(vd$P.Value)
  vd$class <- ifelse(vd$adj.P.Val < fdr_cut & vd$logFC > 0, paste("FDR<0.05, higher in", LAB1),
              ifelse(vd$adj.P.Val < fdr_cut & vd$logFC < 0, paste("FDR<0.05, higher in", LAB2),
              ifelse(vd$P.Value < 0.05, "nominal p<0.05 only", "NS")))
  cls_cols <- setNames(c(arm_cols[[1]], arm_cols[[2]], "grey40", "grey80"),
                       c(paste("FDR<0.05, higher in", LAB1), paste("FDR<0.05, higher in", LAB2),
                         "nominal p<0.05 only", "NS"))
  fdr_line <- if (any(de$adj.P.Val < fdr_cut)) max(de$P.Value[de$adj.P.Val < fdr_cut]) else NA
  pv <- ggplot(vd, aes(logFC, neglogp, colour = class)) +
    geom_point(size = 0.7, alpha = 0.7) + scale_colour_manual(values = cls_cols, drop = FALSE) +
    geom_vline(xintercept = 0, linetype = 2) +
    geom_hline(yintercept = -log10(0.05), linetype = 3, colour = "grey50") +
    geom_text_repel(data = head(vd, 20), aes(label = gene), size = 3, max.overlaps = 50,
                    show.legend = FALSE) +
    labs(title = paste("Volcano:", LAB1, "vs", LAB2, "(baseline tumours)"),
         subtitle = paste0("logFC > 0 = higher in ", LAB1, "; dotted line p = 0.05",
                           if (!is.na(fdr_line)) "; dashed red = FDR 0.05" else
                             "; no gene reaches FDR < 0.05 (expected: randomized, pre-treatment)"),
         x = paste0("log2 fold change (", LAB1, " - ", LAB2, ")"), y = "-log10 p-value", colour = NULL) +
    theme_bw() + theme(legend.position = "bottom")
  if (!is.na(fdr_line)) pv <- pv + geom_hline(yintercept = -log10(fdr_line), linetype = 2, colour = "red")
  save_gg(pv, file.path(dirs["gene_cmp"], "volcano_Sun_vs_AveAxi.png"), 9, 7.5)

  top50 <- head(de$gene, 50)
  plot_heat(expr[top50, ], file.path(dirs["gene_cmp"], "heatmap_top50_genes.png"),
            paste0("Top 50 genes by limma p (", LAB1, " vs ", LAB2, "), z-scored log2TPM"))
  stats_g <- data.frame(feature = de$gene, logFC = de$logFC, P.Value = de$P.Value, adj.P.Val = de$adj.P.Val)
  plot_box(expr, head(de$gene, 12), stats_g, file.path(dirs["gene_cmp"], "boxplots_top12_genes.png"),
           paste("Top 12 genes:", LAB1, "vs", LAB2), "log2 TPM")
})

# ============================ 5. Pathway expression comparison ===============
msg("5. Pathway-level comparison (S16, S14, Hallmark GSVA)")
gsva_h <- safe_run("GSVA", {
  msg("   GSVA (Hallmark) on ", nrow(expr), " genes x ", ncol(expr), " samples ...")
  par <- gsvaParam(expr, hall_list, kcdf = "Gaussian", minSize = 10, maxSize = 500)
  g <- gsva(par, verbose = FALSE)
  g <- as.matrix(g)[, clin$ID]
  wcsv(data.frame(pathway = rownames(g), g, check.names = FALSE),
       file.path(dirs["path_cmp"], "Hallmark_GSVA_scores.csv"))
  g
})

compare_features <- function(mat, label, ylab, outdir) {
  mat <- mat[apply(mat, 1, function(x) sum(is.finite(x)) >= 20 && sd(x, na.rm = TRUE) > 0), , drop = FALSE]
  ok <- colSums(is.finite(mat)) == nrow(mat)
  lim <- limma_scores(mat[, ok], design[ok, ], cm)
  lim$wilcox_p <- sapply(lim$feature, function(f)
    suppressWarnings(wilcox.test(mat[f, ] ~ clin$arm)$p.value))
  lim$wilcox_FDR <- p.adjust(lim$wilcox_p, "BH")
  lim$mean_Sunitinib <- rowMeans(mat[lim$feature, clin$arm == ARM1], na.rm = TRUE)
  lim$mean_AveAxi    <- rowMeans(mat[lim$feature, clin$arm == ARM2], na.rm = TRUE)
  lim$direction <- ifelse(lim$logFC > 0, paste("Higher in", LAB1), paste("Higher in", LAB2))
  # NB: for scores, "logFC" = difference in score units (Sunitinib - Avelumab_Axitinib)
  wcsv(lim, file.path(outdir, paste0(label, "_Sun_vs_AveAxi_limma_wilcoxon.csv")))
  # heatmap of all features
  plot_heat(mat[lim$feature, ], file.path(outdir, paste0(label, "_heatmap.png")),
            paste0(label, " scores by arm (z-scored; rows clustered)"),
            cluster_rows = TRUE, fontsize_row = if (nrow(mat) > 60) 5 else 7,
            height = max(6, 0.14 * nrow(mat) + 3))
  plot_box(mat, head(lim$feature, 12), lim, file.path(outdir, paste0(label, "_boxplots_top12.png")),
           paste0(label, ": top 12 by limma p (", LAB1, " vs ", LAB2, ")"), ylab)
  # barplot of t for all features
  bd <- lim; bd$feature <- factor(bd$feature, levels = bd$feature[order(bd$t)])
  bd$sig <- ifelse(bd$adj.P.Val < fdr_cut, "FDR<0.05", ifelse(bd$P.Value < 0.05, "p<0.05", "NS"))
  pb <- ggplot(bd, aes(t, feature, fill = sig)) + geom_col() +
    scale_fill_manual(values = c("FDR<0.05" = "#B2182B", "p<0.05" = "#F4A582", NS = "grey75"), drop = FALSE) +
    geom_vline(xintercept = 0) +
    labs(title = paste0(label, ": limma t (", LAB1, " - ", LAB2, ")"),
         subtitle = paste("t > 0 = higher in", LAB1), x = "moderated t", y = NULL, fill = NULL) +
    theme_bw() + theme(axis.text.y = element_text(size = if (nrow(bd) > 60) 5 else 7))
  save_gg(pb, file.path(outdir, paste0(label, "_barplot_t.png")), 9, max(5, 0.13 * nrow(bd) + 2))
  invisible(lim)
}
safe_run("S16 compare", compare_features(s16, "S16_pathway_scores", "score", dirs["path_cmp"]))
safe_run("S14 compare", compare_features(s14, "S14_immune_deconvolution", "estimated fraction", dirs["path_cmp"]))
if (!is.null(gsva_h))
  safe_run("GSVA compare", compare_features(gsva_h, "Hallmark_GSVA", "GSVA score", dirs["path_cmp"]))

# ============================ 6. PFS biomarkers ==============================
# Endpoint: PFS (months), event = 1 - PFS_P_CNSR.
# (a) PER-ARM Cox: within each arm separately, PFS ~ z + AGE + SEX + PDL1FL,
#     z = feature standardized WITHIN the arm -> HR per 1 SD; BH FDR within arm.
#     = prognostic association of the feature under that treatment.
# (b) INTERACTION Cox (formal predictive test), all patients:
#     PFS ~ z + Sun + z:Sun + AGE + SEX + PDL1FL, z standardized over all patients.
#     HR_AveAxi = exp(b_z); HR_Sunitinib = exp(b_z + b_int) with SE from vcov
#     (Var = V_zz + V_ii + 2 V_zi); HR ratio = exp(b_int) = HR_Sun / HR_AveAxi.
#     (Arm-specific HRs differ slightly from (a) because covariate effects and
#      the SD scaling are shared across arms in this model.)
# Models are fitted once each with survival::coxph.fit (Efron ties) on a
# pre-built design matrix for speed; Wald 95% CI use qnorm(0.975).
y_all <- Surv(clin$PFS_time, clin$PFS_event)
cov_mat <- cbind(AGE = clin$AGE, SEXM = as.numeric(clin$SEX == "M"),
                 PDL1Y = as.numeric(clin$PDL1FL == "Y"))
sun_ind <- as.numeric(clin$arm == ARM1)
arm_idx <- list(Sunitinib = which(clin$arm == ARM1), Avelumab_Axitinib = which(clin$arm == ARM2))
qz <- qnorm(0.975)

cox_fit_fast <- function(X, y) {
  warn <- FALSE
  fit <- tryCatch(withCallingHandlers(
    survival::coxph.fit(x = X, y = y, strata = NULL, offset = NULL, init = NULL,
                        control = survival::coxph.control(), weights = NULL,
                        method = "efron", rownames = NULL, resid = FALSE),
    warning = function(w) { warn <<- TRUE; invokeRestart("muffleWarning") }),
    error = function(e) NULL)
  if (is.null(fit) || any(!is.finite(fit$coefficients)) || any(!is.finite(diag(fit$var)))) return(NULL)
  list(b = fit$coefficients, V = fit$var, warn = warn)
}

# mat: features x samples (columns aligned to clin). Returns list(per-arm tables, interaction table)
run_cox_features <- function(mat, label, progress_every = 1000) {
  feats <- rownames(mat); nf <- length(feats)
  arm_res <- lapply(names(arm_idx), function(a) matrix(NA_real_, nf, 8,
    dimnames = list(feats, c("n", "events", "logHR", "SE", "z", "p", "converge_warning", "sd_raw"))))
  names(arm_res) <- names(arm_idx)
  int_res <- matrix(NA_real_, nf, 9, dimnames = list(feats,
    c("n", "b_AveAxi", "se_AveAxi", "b_Sun", "se_Sun", "b_int", "se_int", "p_int", "converge_warning")))
  t0 <- Sys.time()
  for (i in seq_len(nf)) {
    x <- mat[i, ]
    # (a) per arm
    for (a in names(arm_idx)) {
      idx <- arm_idx[[a]]; idx <- idx[is.finite(x[idx])]
      xa <- x[idx]
      if (length(idx) < 30 || sd(xa) == 0 || length(unique(xa)) < 5) next
      z <- (xa - mean(xa)) / sd(xa)
      f <- cox_fit_fast(cbind(z = z, cov_mat[idx, , drop = FALSE]), y_all[idx])
      if (is.null(f)) next
      b <- f$b[1]; se <- sqrt(f$V[1, 1])
      arm_res[[a]][i, ] <- c(length(idx), sum(clin$PFS_event[idx]), b, se, b / se,
                             2 * pnorm(-abs(b / se)), f$warn, sd(xa))
    }
    # (b) interaction
    ok <- which(is.finite(x))
    if (length(ok) >= 60 && sd(x[ok]) > 0 && length(unique(x[ok])) >= 5) {
      z <- (x[ok] - mean(x[ok])) / sd(x[ok])
      X <- cbind(z = z, sun = sun_ind[ok], z_sun = z * sun_ind[ok], cov_mat[ok, , drop = FALSE])
      f <- cox_fit_fast(X, y_all[ok])
      if (!is.null(f)) {
        V <- f$V; b <- f$b
        bs <- b[1] + b[3]; ses <- sqrt(max(V[1, 1] + V[3, 3] + 2 * V[1, 3], 0))
        int_res[i, ] <- c(length(ok), b[1], sqrt(V[1, 1]), bs, ses, b[3], sqrt(V[3, 3]),
                          2 * pnorm(-abs(b[3] / sqrt(V[3, 3]))), f$warn)
      }
    }
    if (i %% progress_every == 0 || i == nf) {
      el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
      msg(sprintf("   Cox %s: %d/%d features (%.1f min elapsed, ~%.1f min left)",
                  label, i, nf, el, el / i * (nf - i)))
    }
  }
  per_arm <- lapply(names(arm_res), function(a) {
    r <- as.data.frame(arm_res[[a]]); r$feature <- rownames(r); r <- r[is.finite(r$logHR), ]
    r$arm <- a
    r$HR_per_SD <- exp(r$logHR); r$CI95_low <- exp(r$logHR - qz * r$SE)
    r$CI95_high <- exp(r$logHR + qz * r$SE)
    r$FDR <- p.adjust(r$p, "BH")
    r$direction <- ifelse(r$logHR > 0, "higher = worse PFS", "higher = better PFS")
    r <- r[order(r$p), c("feature", "arm", "n", "events", "HR_per_SD", "CI95_low", "CI95_high",
                         "logHR", "SE", "z", "p", "FDR", "direction", "converge_warning", "sd_raw")]
    rownames(r) <- NULL; r
  })
  names(per_arm) <- names(arm_res)
  ir <- as.data.frame(int_res); ir$feature <- rownames(ir); ir <- ir[is.finite(ir$b_int), ]
  inter <- data.frame(
    feature = ir$feature, n = ir$n,
    HR_Sunitinib = exp(ir$b_Sun), CI95_low_Sunitinib = exp(ir$b_Sun - qz * ir$se_Sun),
    CI95_high_Sunitinib = exp(ir$b_Sun + qz * ir$se_Sun),
    p_Sunitinib = 2 * pnorm(-abs(ir$b_Sun / ir$se_Sun)),
    HR_AveAxi = exp(ir$b_AveAxi), CI95_low_AveAxi = exp(ir$b_AveAxi - qz * ir$se_AveAxi),
    CI95_high_AveAxi = exp(ir$b_AveAxi + qz * ir$se_AveAxi),
    p_AveAxi = 2 * pnorm(-abs(ir$b_AveAxi / ir$se_AveAxi)),
    HR_ratio_Sun_vs_AveAxi = exp(ir$b_int), CI95_low_ratio = exp(ir$b_int - qz * ir$se_int),
    CI95_high_ratio = exp(ir$b_int + qz * ir$se_int),
    z_interaction = ir$b_int / ir$se_int, p_interaction = ir$p_int,
    converge_warning = ir$converge_warning)
  inter$FDR_Sunitinib   <- p.adjust(inter$p_Sunitinib, "BH")
  inter$FDR_AveAxi      <- p.adjust(inter$p_AveAxi, "BH")
  inter$FDR_interaction <- p.adjust(inter$p_interaction, "BH")
  inter <- inter[order(inter$p_interaction), ]; rownames(inter) <- NULL
  list(per_arm = per_arm, interaction = inter)
}

# ---- plotting helpers for survival results ----
forest_arm <- function(r, title, n = top_n_forest, xlab = "HR per 1 SD (95% CI)") {
  d <- head(r[order(r$p), ], n)
  if (!nrow(d)) return(NULL)
  d$feature <- factor(d$feature, levels = rev(d$feature))
  d$lab <- paste0("p=", fmt_p(d$p), "  FDR=", fmt_p(d$FDR))
  xr <- range(c(d$CI95_low, d$CI95_high), na.rm = TRUE)
  ggplot(d, aes(HR_per_SD, feature, colour = direction)) +
    geom_vline(xintercept = 1, linetype = 2) +
    geom_errorbar(aes(xmin = CI95_low, xmax = CI95_high), orientation = "y", width = 0.25) +
    geom_point(size = 2) +
    geom_text(aes(x = xr[2] * 1.15, label = lab), hjust = 0, size = 2.5, colour = "grey20") +
    scale_x_log10(expand = expansion(mult = c(0.05, 0.9))) +
    scale_colour_manual(values = c("higher = worse PFS" = "#B2182B", "higher = better PFS" = "#2166AC")) +
    labs(title = title, subtitle = sprintf("n = %d, events = %d; adj. age, sex, PD-L1; %d with FDR<0.05",
                                           d$n[1], d$events[1], sum(r$FDR < fdr_cut)),
         x = xlab, y = NULL, colour = NULL) +
    theme_bw() + theme(legend.position = "bottom", axis.text.y = element_text(size = 7))
}
forest_interaction <- function(inter, title, n = top_n_forest) {
  d <- head(inter, n)
  if (!nrow(d)) return(NULL)
  lv <- rev(d$feature)
  long <- rbind(
    data.frame(feature = d$feature, arm = LAB1, HR = d$HR_Sunitinib, lo = d$CI95_low_Sunitinib,
               hi = d$CI95_high_Sunitinib),
    data.frame(feature = d$feature, arm = LAB2, HR = d$HR_AveAxi, lo = d$CI95_low_AveAxi,
               hi = d$CI95_high_AveAxi))
  long$feature <- factor(long$feature, levels = lv); long$arm <- factor(long$arm, levels = c(LAB1, LAB2))
  p1 <- ggplot(long, aes(HR, feature, colour = arm)) + geom_vline(xintercept = 1, linetype = 2) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.3, position = position_dodge(width = 0.6)) +
    geom_point(size = 1.8, position = position_dodge(width = 0.6)) + scale_x_log10() +
    scale_colour_manual(values = setNames(unname(arm_cols), c(LAB1, LAB2))) +
    labs(title = title, subtitle = "HR per 1 SD in each arm (interaction model; adj. age, sex, PD-L1)",
         x = "HR per 1 SD (95% CI)", y = NULL, colour = NULL) +
    theme_bw() + theme(legend.position = "bottom", axis.text.y = element_text(size = 7))
  d$feature <- factor(d$feature, levels = lv)
  p2 <- ggplot(d, aes(HR_ratio_Sun_vs_AveAxi, feature)) + geom_vline(xintercept = 1, linetype = 2) +
    geom_errorbar(aes(xmin = CI95_low_ratio, xmax = CI95_high_ratio), orientation = "y", width = 0.25) +
    geom_point(size = 2, colour = "black") +
    geom_text(aes(x = max(CI95_high_ratio) * 1.1,
                  label = paste0("p=", fmt_p(p_interaction), " FDR=", fmt_p(FDR_interaction))),
              hjust = 0, size = 2.4) +
    scale_x_log10(expand = expansion(mult = c(0.05, 0.9))) +
    labs(title = "Interaction", subtitle = paste("HR ratio =", LAB1, "/", LAB2),
         x = "HR ratio (95% CI)", y = NULL) +
    theme_bw() + theme(axis.text.y = element_blank())
  p1 + p2 + plot_layout(widths = c(1.2, 1))
}
scatter_arms <- function(res, title, n_lab = 15) {
  a <- res$per_arm$Sunitinib; b <- res$per_arm$Avelumab_Axitinib
  m <- merge(a[, c("feature", "logHR", "p", "FDR")], b[, c("feature", "logHR", "p", "FDR")],
             by = "feature", suffixes = c("_Sun", "_AveAxi"))
  m$class <- ifelse(m$p_Sun < 0.05 & m$p_AveAxi < 0.05, "p<0.05 in both",
             ifelse(m$p_Sun < 0.05, paste("p<0.05", LAB1, "only"),
             ifelse(m$p_AveAxi < 0.05, paste("p<0.05", LAB2, "only"), "NS")))
  lab <- unique(c(head(m$feature[order(m$p_Sun)], n_lab %/% 2), head(m$feature[order(m$p_AveAxi)], n_lab %/% 2)))
  r <- suppressWarnings(cor(m$logHR_Sun, m$logHR_AveAxi))
  ggplot(m, aes(logHR_Sun, logHR_AveAxi, colour = class)) +
    geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
    geom_point(size = if (nrow(m) > 1000) 0.5 else 1.5, alpha = 0.6) +
    geom_text_repel(data = m[m$feature %in% lab, ], aes(label = feature), size = 2.6,
                    max.overlaps = 40, show.legend = FALSE) +
    scale_colour_manual(values = setNames(c("purple", arm_cols[[1]], arm_cols[[2]], "grey75"),
      c("p<0.05 in both", paste("p<0.05", LAB1, "only"), paste("p<0.05", LAB2, "only"), "NS"))) +
    labs(title = title, subtitle = sprintf("Per-arm Cox log HR per SD; Pearson r = %.2f", r),
         x = paste("log HR in", LAB1), y = paste("log HR in", LAB2), colour = NULL) +
    theme_bw() + theme(legend.position = "bottom")
}
km_feature <- function(x, idx, feat, file, subtitle) {
  d <- clin[idx, ]; d$val <- x[idx]; d <- d[is.finite(d$val), ]
  d$group <- factor(ifelse(d$val > median(d$val), "High", "Low"), levels = c("High", "Low"))
  fit <- survfit(Surv(PFS_time, PFS_event) ~ group, data = d)
  safe_png(file, draw_km(fit, d, c("High", "Low"), c("#B2182B", "#2166AC"),
                         paste(feat, "(median split within arm)"), subtitle), 7, 7)
}
km_interaction <- function(x, feat, file, subtitle = NULL) {
  d <- clin; d$val <- x; d <- d[is.finite(d$val), ]
  hl <- ifelse(d$val > median(d$val), "High", "Low")
  lv <- c(paste("High /", LAB1), paste("Low /", LAB1), paste("High /", LAB2), paste("Low /", LAB2))
  d$grp <- factor(paste(hl, "/", ifelse(d$arm == ARM1, LAB1, LAB2)), levels = lv)
  fit <- survfit(Surv(PFS_time, PFS_event) ~ grp, data = d)
  safe_png(file, draw_km(fit, d, lv, c("#D55E00", "#F0B27A", "#0072B2", "#85C1E9"),
                         paste0(feat, ": expression (overall median) x arm"), subtitle,
                         show_p = FALSE), 9.5, 8.5)
}

# full output for one feature family
report_cox <- function(res, mat, label, outdir, km_n = 6, km = TRUE) {
  for (a in names(res$per_arm)) {
    wcsv(res$per_arm[[a]], file.path(outdir, paste0(label, "_Cox_PFS_", a, "_arm.csv")))
  }
  wcsv(res$interaction, file.path(outdir, paste0(label, "_Cox_PFS_interaction.csv")))
  pa <- forest_arm(res$per_arm$Sunitinib, paste0(label, ": top ", top_n_forest, " PFS-associated in ", LAB1, " arm"))
  pb <- forest_arm(res$per_arm$Avelumab_Axitinib, paste0(label, ": top ", top_n_forest, " PFS-associated in ", LAB2, " arm"))
  nrow_f <- min(top_n_forest, max(nrow(res$per_arm[[1]]), nrow(res$per_arm[[2]])))
  h <- max(5, 0.22 * nrow_f + 2.5)
  if (!is.null(pa)) save_gg(pa, file.path(outdir, paste0(label, "_PFS_top30_Sunitinib.png")), 9, h)
  if (!is.null(pb)) save_gg(pb, file.path(outdir, paste0(label, "_PFS_top30_AveAxi.png")), 9, h)
  if (!is.null(pa) && !is.null(pb))
    save_gg(pa + pb, file.path(outdir, paste0(label, "_PFS_top30_both_arms_side_by_side.png")), 17, h)
  pi <- forest_interaction(res$interaction, paste0(label, ": top ", top_n_forest, " by treatment interaction"))
  if (!is.null(pi)) save_gg(pi, file.path(outdir, paste0(label, "_PFS_interaction_top30.png")), 14,
                            max(5, 0.26 * min(top_n_forest, nrow(res$interaction)) + 2.5))
  save_gg(scatter_arms(res, paste0(label, ": PFS association, ", LAB1, " vs ", LAB2, " arm")),
          file.path(outdir, paste0(label, "_logHR_Sun_vs_AveAxi_scatter.png")), 8, 8)
  if (km) {
    kd <- file.path(outdir, paste0(label, "_KM")); dir.create(kd, showWarnings = FALSE)
    for (a in names(res$per_arm)) {
      r <- head(res$per_arm[[a]], km_n)
      for (j in seq_len(nrow(r))) km_feature(mat[r$feature[j], ], arm_idx[[a]], r$feature[j],
        file.path(kd, paste0("KM_", a, "_", j, "_", safe_name(r$feature[j]), ".png")),
        sprintf("%s arm; Cox adj. HR/SD = %.2f, p = %s, FDR = %s", a, r$HR_per_SD[j], fmt_p(r$p[j]), fmt_p(r$FDR[j])))
    }
    ri <- head(res$interaction, 4)
    for (j in seq_len(nrow(ri))) km_interaction(mat[ri$feature[j], ], ri$feature[j],
      file.path(kd, paste0("KM_interaction_", j, "_", safe_name(ri$feature[j]), ".png")),
      sprintf("HR/SD %s = %.2f, %s = %.2f; interaction p = %s, FDR = %s", LAB1, ri$HR_Sunitinib[j],
              LAB2, ri$HR_AveAxi[j], fmt_p(ri$p_interaction[j]), fmt_p(ri$FDR_interaction[j])))
  }
  summ <- data.frame(
    family = label,
    model = c(paste0("per-arm ", names(res$per_arm)), "interaction"),
    n_tested = c(sapply(res$per_arm, nrow), nrow(res$interaction)),
    n_FDR05 = c(sapply(res$per_arm, function(r) sum(r$FDR < fdr_cut)),
                sum(res$interaction$FDR_interaction < fdr_cut)),
    n_p05 = c(sapply(res$per_arm, function(r) sum(r$p < 0.05)), sum(res$interaction$p_interaction < 0.05)))
  print(summ)
  summ
}

# ---- 6a. genes ----
msg("6. PFS Cox models: genes")
cox_genes_mat <- expr
if (test_mode) {
  cox_genes_mat <- expr[head(order(apply(expr, 1, var), decreasing = TRUE), n_test_genes), ]
  msg("   TEST MODE: Cox limited to ", nrow(cox_genes_mat), " most variable genes")
}
cox_gene <- run_cox_features(cox_genes_mat, "genes")
saveRDS(cox_gene, file.path(dirs["pfs_gene"], "cox_genes_results.rds"))
cox_summ <- list()
cox_summ$genes <- safe_run("report genes", report_cox(cox_gene, cox_genes_mat, "genes", dirs["pfs_gene"]))

# Sanity check of the fast fitter against coxph() for the top gene of each arm
safe_run("coxph check", {
  chk <- do.call(rbind, lapply(names(arm_idx), function(a) {
    g <- cox_gene$per_arm[[a]]$feature[1]; idx <- arm_idx[[a]]
    d <- clin[idx, ]; d$z <- as.numeric(scale(cox_genes_mat[g, idx]))
    s <- summary(coxph(Surv(PFS_time, PFS_event) ~ z + AGE + SEX + PDL1FL, data = d, ties = "efron"))
    data.frame(arm = a, gene = g, HR_fast = cox_gene$per_arm[[a]]$HR_per_SD[1],
               HR_coxph = s$conf.int["z", 1], p_fast = cox_gene$per_arm[[a]]$p[1],
               p_coxph = s$coefficients["z", 5])
  }))
  print(chk); wcsv(chk, file.path(dirs["pfs_gene"], "check_fast_cox_vs_coxph.csv"))
})

# ---- 6b. pathway / immune features ----
msg("7. PFS Cox models: S16 pathway scores, S14 immune, Hallmark GSVA")
feature_sets <- list(S16_pathway_scores = s16, S14_immune_deconvolution = s14)
if (!is.null(gsva_h)) feature_sets$Hallmark_GSVA <- gsva_h
cox_feat <- list()
for (nm in names(feature_sets)) {
  cox_feat[[nm]] <- safe_run(paste("Cox", nm), run_cox_features(feature_sets[[nm]], nm, progress_every = 1e6))
  if (!is.null(cox_feat[[nm]]))
    cox_summ[[nm]] <- safe_run(paste("report", nm),
                               report_cox(cox_feat[[nm]], feature_sets[[nm]], nm, dirs["pfs_path"], km_n = 4))
}
saveRDS(cox_feat, file.path(dirs["pfs_path"], "cox_feature_results.rds"))
wcsv(do.call(rbind, cox_summ), file.path(out_dir, "PFS_Cox_summary_all_feature_families.csv"))

# ============================ 8. Survival-ranked GSEA ========================
# Rank genes by per-arm Cox Wald z (positive = higher expression -> higher hazard
# = worse PFS in that arm). A third ranking uses the interaction z
# (positive = expression is more adverse in Sunitinib than in Avelumab+Axitinib).
msg("8. Survival-ranked GSEA")
gsea_pfs_summary <- list()
for (a in names(cox_gene$per_arm)) {
  r <- cox_gene$per_arm[[a]]
  gsea_pfs_summary[[a]] <- safe_run(paste("PFS GSEA", a), run_gsea_suite(
    stat = setNames(r$z, r$feature), fc = setNames(r$logHR, r$feature),
    tag = paste0("PFS_", a), outdir = dirs["pfs_gsea"],
    pos_lab = "higher expr = worse PFS", neg_lab = "higher expr = better PFS"))
}
ri <- cox_gene$interaction
gsea_pfs_summary$interaction <- safe_run("PFS GSEA interaction", run_gsea_suite(
  stat = setNames(ri$z_interaction, ri$feature), fc = setNames(log(ri$HR_ratio_Sun_vs_AveAxi), ri$feature),
  tag = "PFS_interaction_Sun_vs_AveAxi", outdir = dirs["pfs_gsea"],
  pos_lab = paste("more adverse in", LAB1), neg_lab = paste("more adverse in", LAB2),
  collections = c("HALLMARK", "JAVELIN_S15", "KEGG"), do_pathview = FALSE))
gsea_pfs_summary <- do.call(rbind, gsea_pfs_summary)
if (!is.null(gsea_pfs_summary)) {
  print(gsea_pfs_summary); wcsv(gsea_pfs_summary, file.path(dirs["pfs_gsea"], "PFS_GSEA_summary.csv"))
}

# ============================ 9. Proportional-hazards checks =================
# cox.zph on the full coxph() model for the top-10 features of each per-arm
# analysis (genes and S16 pathway scores) and the top-10 interaction genes.
msg("9. PH checks")
ph_one <- function(x, idx, feat, model, family) {
  d <- clin[idx, ]; d$z <- as.numeric(scale(x[idx]))
  d <- d[is.finite(d$z), ]
  fml <- if (model == "interaction") Surv(PFS_time, PFS_event) ~ z * arm + AGE + SEX + PDL1FL else
    Surv(PFS_time, PFS_event) ~ z + AGE + SEX + PDL1FL
  fit <- tryCatch(coxph(fml, data = d, ties = "efron"), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  zp <- tryCatch(cox.zph(fit)$table, error = function(e) NULL)
  if (is.null(zp)) return(NULL)
  ft <- grep("^z", rownames(zp), value = TRUE)
  data.frame(family = family, model = model, feature = feat,
             term = c(ft, "GLOBAL"), PH_p = zp[c(ft, "GLOBAL"), "p"],
             PH_violation_p05 = zp[c(ft, "GLOBAL"), "p"] < 0.05)
}
safe_run("PH", {
  ph <- list()
  fam <- list(genes = list(res = cox_gene, mat = cox_genes_mat),
              S16_pathway_scores = list(res = cox_feat$S16_pathway_scores, mat = s16))
  for (fn in names(fam)) {
    if (is.null(fam[[fn]]$res)) next
    for (a in names(arm_idx)) for (f in head(fam[[fn]]$res$per_arm[[a]]$feature, 10))
      ph[[length(ph) + 1]] <- ph_one(fam[[fn]]$mat[f, ], arm_idx[[a]], f, a, fn)
    for (f in head(fam[[fn]]$res$interaction$feature, 10))
      ph[[length(ph) + 1]] <- ph_one(fam[[fn]]$mat[f, ], seq_len(nrow(clin)), f, "interaction", fn)
  }
  ph <- do.call(rbind, ph)
  wcsv(ph, file.path(dirs["ph"], "PH_checks_shortlisted_features.csv"))
  msg("   PH violations (p<0.05) in ", sum(ph$PH_violation_p05 & ph$term != "GLOBAL"),
      " of ", sum(ph$term != "GLOBAL"), " feature terms checked")
})

# ============================ 10. Wrap up ====================================
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
msg("Done. Results in: ", normalizePath(out_dir))
