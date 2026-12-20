###############################################################################
# R_tcga.R  --  TCGA-KIRC (clear-cell renal cell carcinoma), GDC STAR-Counts
#
# WHAT THIS SCRIPT DOES
#   01_QC                  library sizes, logCPM densities, MDS and PCA (Normal vs Tumor)
#   02_DE                  edgeR filterByExpr + TMM + limma-voom, contrast  Normal - Tumor
#                          * PRIMARY model : all samples, patient-blocked (limma
#                            duplicateCorrelation), because all 72 normals come from patients
#                            who also contributed a tumour (they are not independent samples)
#                          * sensitivity 1 : naive model without blocking (what the old script did)
#                          * sensitivity 2 : strictly paired analysis of the 72 tumour/normal pairs
#   03_GSEA                clusterProfiler GSEA (GO BP, KEGG, MSigDB Hallmark) on the DE ranking,
#                          following https://learn.gencore.bio.nyu.edu/transcriptomics/gene_set_enrichment_analysis.html
#                          dotplot, emapplot (enrichment map), cnetplot (net plot), ridgeplot,
#                          gseaplot / gseaplot2, heatplot, pathview (KEGG)
#   04_expression_comparison  gene-level Normal vs Tumor: volcano, MA, heatmap, boxplots, paired lines
#   05_pathway_scores      per-sample GSVA (or ssGSEA) Hallmark (+ KEGG) scores, limma Normal vs
#                          Tumor, heatmap, boxplots, barplot
#   06_survival            primary tumours only (one per patient): overall survival (OS)
#                          per-gene Cox (HR per SD of logCPM) adjusted for age, sex, stage, grade;
#                          unadjusted vs adjusted; forest, KM, PH checks; clinical-only model;
#                          per-pathway-score Cox (Hallmark GSVA); survival-ranked GSEA
#
# CONTRAST DIRECTION (reversed relative to the old script, on request)
#   logFC = Normal - Tumor.   logFC > 0 / NES > 0  =  HIGHER / ENRICHED IN NORMAL kidney.
#                             logFC < 0 / NES < 0  =  HIGHER / ENRICHED IN TUMOR.
#   Survival: HR > 1 / Wald z > 0 / NES > 0 = higher expression (score) -> higher hazard (worse OS).
#
# INPUTS (paths relative to this script's folder, i.e. R_claude/tcga/)
#   SummarizedExperiment loaded from the first that exists:
#     1) results_tcga/cache/TCGA_KIRC_STAR_Counts_SE.rds          (this script's own cache)
#     2) ../archive/tcga/TCGA_KIRC_results/TCGA_KIRC_STAR_Counts_SummarizedExperiment.rds
#     3) GDCquery + GDCdownload + GDCprepare (re-uses files already in GDCdata/)
#   Clinical table from the first that works:
#     1) results_tcga/cache/clinical_raw.csv  2) TCGAbiolinks::GDCquery_clinic (internet)
#     3) ../archive/tcga/TCGA_KIRC_results/clinical_raw.csv  4) colData of the SE
#
# CAVEATS
#   * TCGA-KIRC is observational. Normal-vs-tumour and OS associations are descriptive /
#     prognostic, NOT treatment effects and NOT predictive of benefit from any therapy.
#   * "Normal" = adjacent solid-tissue normal (n = 72), all from patients who also have a tumour.
#   * Internet is needed for msigdbr gene sets (downloaded on first use), gseKEGG and pathview
#     (KEGG REST), and GDCquery_clinic. If KEGG is unreachable the script falls back to the
#     MSigDB KEGG_LEGACY collection; pathview is then skipped.
#   * Run time (full mode): ~15-30 min. Slowest steps: the patient-blocked voom/lmFit (~5-10 min,
#     605 samples), GO GSEA (x2), GSVA and pathview downloads. The per-gene Cox loop takes < 1 min.
###############################################################################

## ---------------------------------------------------------------------------
## 0. Working directory + settings
## ---------------------------------------------------------------------------
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
  if (nzchar(p)) setwd(dirname(p))
}
# setwd("c:/Users/qt49/Downloads/R_claude/tcga")

test_mode           <- FALSE   # TRUE = quick run: per-gene Cox limited to n_test_genes genes
n_test_genes        <- 300
out_dir             <- "results_tcga"
gdc_dir             <- "GDCdata"
archive_se_rds      <- "../archive/tcga/TCGA_KIRC_results/TCGA_KIRC_STAR_Counts_SummarizedExperiment.rds"
archive_clinical    <- "../archive/tcga/TCGA_KIRC_results/clinical_raw.csv"
protein_coding_only <- TRUE    # keep only GENCODE protein_coding genes (see section 1 comment)
fdr_cut             <- 0.05
lfc_cut             <- 1       # |log2FC| threshold used only for labelling "strong" DE genes
# Intra-patient correlation for the blocked DE model (limma::duplicateCorrelation):
#  "paired" = estimate it from the 72 patients that have both samples (144 samples; ~2 min/pass);
#  "all"    = estimate from all 605 samples (statistically a bit more efficient but ~0.2 s/gene,
#             i.e. ~1 h per pass on all genes -> combine with dupcor_max_genes, e.g. 1000).
#  Singletons carry no information on within-patient similarity, so "paired" is a sound default.
dupcor_samples      <- "paired"
dupcor_max_genes    <- NULL    # NULL = all genes; or a number of randomly chosen genes
pathway_score_method <- "gsva" # "gsva" or "ssgsea"
include_kegg_scores <- TRUE    # also compute KEGG_LEGACY pathway scores (in addition to Hallmark)
adjust_for_grade    <- TRUE    # survival models: add tumour grade (G1-2 / G3 / G4) to age+sex+stage
run_pathview        <- TRUE
seed                <- 20261220
set.seed(seed)
options(stringsAsFactors = FALSE, timeout = 1200)

## ---------------------------------------------------------------------------
## 0b. Packages (installs what is missing)
## ---------------------------------------------------------------------------
cran_pkgs <- c("ggplot2", "ggrepel", "pheatmap", "survival", "survminer", "ggridges",
               "data.table", "msigdbr", "statmod", "BiocManager")
bioc_pkgs <- c("limma", "edgeR", "SummarizedExperiment", "TCGAbiolinks", "clusterProfiler",
               "enrichplot", "DOSE", "org.Hs.eg.db", "GSVA", "pathview")
repos <- getOption("repos")
if (is.null(repos) || !nzchar(repos["CRAN"]) || repos["CRAN"] == "@CRAN@") options(repos = c(CRAN = "https://cloud.r-project.org"))
for (p in cran_pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
for (p in bioc_pkgs) if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, ask = FALSE, update = FALSE)

suppressPackageStartupMessages({
  library(SummarizedExperiment); library(edgeR); library(limma)
  library(clusterProfiler); library(enrichplot); library(org.Hs.eg.db)
  library(ggplot2); library(ggrepel); library(pheatmap)
  library(survival); library(survminer); library(GSVA); library(pathview)  # pathview must be attached (data(bods))
})

dirs <- c(qc = "01_QC", de = "02_DE", gsea = "03_GSEA", expr = "04_expression_comparison",
          score = "05_pathway_scores", surv = "06_survival", cache = "cache")
dirs <- setNames(file.path(out_dir, dirs), names(dirs))
for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)
for (d in c("GO_BP", "KEGG", "Hallmark")) dir.create(file.path(dirs["gsea"], d), showWarnings = FALSE)
dir.create(file.path(dirs["surv"], "survival_ranked_GSEA"), showWarnings = FALSE)

grp_cols <- c(Normal = "#2C7BB6", Tumor = "#D7191C")
lab_N <- "Higher in Normal"; lab_T <- "Higher in Tumor"
msg <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)
wcsv <- function(x, f) data.table::fwrite(as.data.frame(x), f)

# --- plotting helpers: one failing plot never stops the run ------------------
save_gg <- function(p, file, width = 8, height = 6, dpi = 200) {
  tryCatch({
    ggsave(file, p, width = width, height = height, dpi = dpi, bg = "white", limitsize = FALSE)
    invisible(TRUE)
  }, error = function(e) { message("   [plot skipped] ", basename(file), ": ", conditionMessage(e)); invisible(FALSE) })
}
safe_png <- function(file, code, width = 8, height = 6, res = 200) {
  png(file, width = width, height = height, units = "in", res = res)
  ok <- tryCatch({
    obj <- code                                     # lazily evaluated here
    if (inherits(obj, c("gg", "ggplot", "gglist", "ggsurvplot", "aplot", "patchwork"))) print(obj)
    TRUE
  }, error = function(e) { message("   [plot skipped] ", basename(file), ": ", conditionMessage(e)); FALSE })
  invisible(dev.off())
  if (!ok && file.exists(file)) unlink(file)
  invisible(ok)
}
zrows <- function(m, cap = 3) { z <- t(scale(t(m))); z[is.na(z)] <- 0; pmin(pmax(z, -cap), cap) }

###############################################################################
## 1. Load SummarizedExperiment, build count matrix by gene symbol, sample sheet
###############################################################################
se_cache_own <- file.path(dirs["cache"], "TCGA_KIRC_STAR_Counts_SE.rds")
if (file.exists(se_cache_own)) {
  msg("Loading SE from own cache: ", se_cache_own); se <- readRDS(se_cache_own)
} else if (file.exists(archive_se_rds)) {
  msg("Loading SE from archived rds: ", archive_se_rds); se <- readRDS(archive_se_rds)
} else {
  msg("No cached SE found: GDCquery/GDCdownload/GDCprepare (re-uses files in ", gdc_dir, ")")
  library(TCGAbiolinks)
  query <- GDCquery(project = "TCGA-KIRC", data.category = "Transcriptome Profiling",
                    data.type = "Gene Expression Quantification", workflow.type = "STAR - Counts",
                    sample.type = c("Primary Tumor", "Solid Tissue Normal"), access = "open")
  GDCdownload(query, directory = gdc_dir, method = "api", files.per.chunk = 20)
  se <- GDCprepare(query, directory = gdc_dir)
  saveRDS(se, se_cache_own)
}
stopifnot("unstranded" %in% assayNames(se))   # raw unstranded STAR gene counts
counts_raw <- as.matrix(assay(se, "unstranded"))
rd <- as.data.frame(rowData(se))

# Gene filtering / symbol collapsing
#  * 44 "_PAR_Y" rows are the Y-chromosome copies of pseudo-autosomal genes; in GDC STAR counts
#    they are all zero (reads are assigned to the X copy). They are removed explicitly instead of
#    being silently summed into the X-copy symbol.
#  * protein_coding_only = TRUE keeps the ~20k protein-coding genes: nearly all GO/KEGG/Hallmark
#    genes are protein coding, and dropping ~40k lncRNA/pseudogene/snoRNA features reduces the
#    multiple-testing burden in DE and survival. Set FALSE to keep all gene types.
#  * Remaining duplicated symbols (a handful) are collapsed by summing raw counts.
keep_row <- !grepl("_PAR_Y$", rownames(counts_raw)) & !is.na(rd$gene_name) & rd$gene_name != ""
if (protein_coding_only && "gene_type" %in% names(rd)) keep_row <- keep_row & rd$gene_type == "protein_coding"
counts_raw <- counts_raw[keep_row, , drop = FALSE]; rd <- rd[keep_row, , drop = FALSE]
n_dup_sym <- sum(duplicated(rd$gene_name))
counts_sym <- rowsum(counts_raw, group = rd$gene_name, reorder = TRUE)
gene_annot <- data.frame(gene = rownames(counts_sym),
                         gene_type = rd$gene_type[match(rownames(counts_sym), rd$gene_name)],
                         ensembl = rd$gene_id[match(rownames(counts_sym), rd$gene_name)])
msg(sprintf("Genes: %d rows kept, %d duplicated symbols collapsed -> %d symbols",
            sum(keep_row), n_dup_sym, nrow(counts_sym)))
rm(counts_raw); invisible(gc())

# Sample sheet from TCGA barcodes: TCGA-TSS-PPPP-SSV-PPR-PPPP-CC
#   chars 1-12 patient, 14-15 sample type (01 = primary tumour, 11 = solid tissue normal),
#   16 vial (A/B), 22-25 plate.
bc <- colnames(counts_sym)
meta_all <- data.frame(sample_id = bc, patient_id = substr(bc, 1, 12), sample_code = substr(bc, 14, 15),
                       vial = substr(bc, 16, 16), plate = substr(bc, 22, 25), tss = substr(bc, 6, 7),
                       lib_size = colSums(counts_sym))
meta_all$group <- ifelse(meta_all$sample_code == "01", "Tumor", ifelse(meta_all$sample_code == "11", "Normal", NA))
if (!is.null(se$sample_type)) {   # cross-check barcode code against GDC annotation
  chk <- table(barcode = meta_all$group, gdc = se$sample_type[match(bc, colnames(se))], useNA = "ifany")
  print(chk)
}
meta_all <- meta_all[!is.na(meta_all$group), ]
# Duplicate aliquots (4 patients have 3 primary-tumour aliquots: 2 x vial A + 1 x vial B):
# keep vial A over B, then the aliquot with the largest library. One sample per patient per group.
meta_all <- meta_all[order(meta_all$patient_id, meta_all$group, meta_all$vial, -meta_all$lib_size), ]
meta_all$kept <- !duplicated(paste(meta_all$patient_id, meta_all$group))
wcsv(meta_all[!meta_all$kept, ], file.path(dirs["qc"], "dropped_duplicate_aliquots.csv"))
meta <- meta_all[meta_all$kept, ]
meta$group <- factor(meta$group, levels = c("Normal", "Tumor"))
both <- intersect(meta$patient_id[meta$group == "Normal"], meta$patient_id[meta$group == "Tumor"])
meta$paired <- meta$patient_id %in% both
rownames(meta) <- meta$sample_id
counts_sym <- counts_sym[, meta$sample_id]
stopifnot(identical(colnames(counts_sym), meta$sample_id))
wcsv(meta, file.path(dirs["qc"], "sample_metadata.csv"))
msg(sprintf("Samples: %d Tumor, %d Normal (%d normals have a matched tumour from the same patient)",
            sum(meta$group == "Tumor"), sum(meta$group == "Normal"), sum(meta$group == "Normal" & meta$paired)))

###############################################################################
## 1b. QC
###############################################################################
msg("QC plots")
save_gg(ggplot(meta, aes(group, lib_size / 1e6, fill = group)) + geom_boxplot(outlier.shape = NA, alpha = .5) +
          geom_jitter(width = .2, size = .6, alpha = .5) + scale_fill_manual(values = grp_cols) + theme_bw() +
          labs(y = "Library size (million reads, protein-coding counts)", x = NULL, title = "Library sizes"),
        file.path(dirs["qc"], "library_sizes.png"), 5, 5)

dge <- DGEList(counts = counts_sym, genes = gene_annot, group = meta$group)
keep <- filterByExpr(dge, group = meta$group)
dge <- dge[keep, , keep.lib.sizes = FALSE]
dge <- normLibSizes(dge)   # TMM (= calcNormFactors)
msg(sprintf("filterByExpr: %d of %d genes kept", sum(keep), length(keep)))
logcpm <- cpm(dge, log = TRUE, prior.count = 2)

dens <- do.call(rbind, lapply(sample(ncol(logcpm), min(120, ncol(logcpm))), function(j) {
  d <- density(logcpm[, j]); data.frame(x = d$x, y = d$y, sample = colnames(logcpm)[j], group = meta$group[j]) }))
save_gg(ggplot(dens, aes(x, y, group = sample, colour = group)) + geom_line(alpha = .4) +
          scale_colour_manual(values = grp_cols) + theme_bw() +
          labs(x = "logCPM (TMM, filtered genes)", y = "density", title = "logCPM distributions (120 random samples)"),
        file.path(dirs["qc"], "logCPM_density.png"), 7, 5)

mds <- plotMDS(logcpm, top = 500, gene.selection = "common", plot = FALSE)  # "pairwise" is very slow for 605 samples
mds_df <- data.frame(meta, dim1 = mds$x, dim2 = mds$y)
save_gg(ggplot(mds_df, aes(dim1, dim2, colour = group, shape = paired)) + geom_point(alpha = .7) +
          scale_colour_manual(values = grp_cols) + theme_bw() +
          labs(x = sprintf("Leading logFC dim 1 (%.0f%%)", 100 * mds$var.explained[1]),
               y = sprintf("Leading logFC dim 2 (%.0f%%)", 100 * mds$var.explained[2]),
               title = "MDS (top 500 genes)", shape = "Patient has\nboth samples"),
        file.path(dirs["qc"], "MDS_Normal_vs_Tumor.png"), 7, 5.5)

top_var <- head(order(apply(logcpm, 1, var), decreasing = TRUE), 1000)
pca <- prcomp(t(logcpm[top_var, ]), scale. = FALSE)
ve <- 100 * pca$sdev^2 / sum(pca$sdev^2)
pca_df <- data.frame(meta, PC1 = pca$x[, 1], PC2 = pca$x[, 2], PC3 = pca$x[, 3])
# Flag samples that sit closer to the OTHER group's centroid (PC1-PC3): possible tumour-contaminated
# normals / normal-rich tumours. They are only reported, not removed.
cent <- sapply(levels(meta$group), function(g) colMeans(pca$x[meta$group == g, 1:3]))
d_own <- sqrt(rowSums((pca$x[, 1:3] - t(cent[, as.character(meta$group)]))^2))
d_oth <- sqrt(rowSums((pca$x[, 1:3] - t(cent[, ifelse(meta$group == "Normal", "Tumor", "Normal")]))^2))
pca_df$closer_to_other_group <- d_oth < d_own
wcsv(pca_df, file.path(dirs["qc"], "PCA_scores.csv"))
wcsv(pca_df[pca_df$closer_to_other_group, ], file.path(dirs["qc"], "samples_clustering_with_other_group.csv"))
msg(sprintf("  %d samples cluster closer to the other group (see 01_QC/samples_clustering_with_other_group.csv)",
            sum(pca_df$closer_to_other_group)))
save_gg(ggplot(pca_df, aes(PC1, PC2, colour = group)) + geom_point(alpha = .7) +
          scale_colour_manual(values = grp_cols) + theme_bw() +
          labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]),
               title = "PCA, 1000 most variable genes (logCPM)"),
        file.path(dirs["qc"], "PCA_Normal_vs_Tumor.png"), 7, 5.5)
save_gg(ggplot(pca_df, aes(PC1, PC2, colour = plate)) + geom_point(alpha = .7) + theme_bw() +
          theme(legend.position = "none") + labs(title = "PCA coloured by sequencing plate (batch check)"),
        file.path(dirs["qc"], "PCA_by_plate.png"), 6, 5)

###############################################################################
## 2. Differential expression: Normal - Tumor
###############################################################################
msg("DE: limma-voom")
design <- model.matrix(~ 0 + group, data = meta); colnames(design) <- levels(meta$group)
contr  <- makeContrasts(Normal_vs_Tumor = Normal - Tumor, levels = design)
block  <- meta$patient_id

# Sensitivity 1: naive model (ignores that 72 normals have a matched tumour) - old script's model
v_naive <- voom(dge, design, plot = FALSE)
fit_naive <- eBayes(contrasts.fit(lmFit(v_naive, design), contr), robust = TRUE)

# PRIMARY: patient-blocked model (limma recommended two-pass voom + duplicateCorrelation)
est_dupcor <- function(obj, max_rows = dupcor_max_genes) {
  cols <- if (dupcor_samples == "paired") which(meta$paired) else seq_len(ncol(obj))
  rows <- if (is.null(max_rows) || max_rows >= nrow(obj)) seq_len(nrow(obj)) else { set.seed(seed); sort(sample(nrow(obj), max_rows)) }
  duplicateCorrelation(obj[rows, cols], design[cols, , drop = FALSE], block = block[cols])
}
t0 <- Sys.time()
dc1 <- est_dupcor(v_naive)
png(file.path(dirs["qc"], "voom_mean_variance_blocked.png"), width = 7, height = 5.5, units = "in", res = 200)
v <- voom(dge, design, block = block, correlation = dc1$consensus.correlation, plot = TRUE)
invisible(dev.off())
dc2 <- est_dupcor(v)
fit <- lmFit(v, design, block = block, correlation = dc2$consensus.correlation)
fit2 <- eBayes(contrasts.fit(fit, contr), robust = TRUE)
msg(sprintf("  intra-patient correlation (consensus) = %.3f  [%.1f min]",
            dc2$consensus.correlation, as.numeric(difftime(Sys.time(), t0, units = "mins"))))

tidy_tt <- function(f, coef = 1) {
  tt <- topTable(f, coef = coef, number = Inf, sort.by = "P", confint = TRUE)
  tt$direction <- ifelse(tt$logFC > 0, lab_N, lab_T)
  tt$significant <- tt$adj.P.Val < fdr_cut
  tt$strong <- tt$significant & abs(tt$logFC) >= lfc_cut
  tt
}
de      <- tidy_tt(fit2)
de_naive <- tidy_tt(fit_naive)
wcsv(de, file.path(dirs["de"], "DE_Normal_vs_Tumor_PRIMARY_patient_blocked_all_genes.csv"))
wcsv(de[de$significant, ], file.path(dirs["de"], "DE_Normal_vs_Tumor_PRIMARY_FDR05.csv"))
wcsv(de_naive, file.path(dirs["de"], "DE_Normal_vs_Tumor_sensitivity_unblocked_all_genes.csv"))

# Sensitivity 2: strictly paired analysis (72 pairs), patient as fixed effect
pm <- meta[meta$paired, ]
pm$group <- relevel(droplevels(pm$group), ref = "Tumor"); pm$patient_id <- factor(pm$patient_id)
design_p <- model.matrix(~ patient_id + group, data = pm)
dge_p <- dge[, pm$sample_id]
v_p <- voom(dge_p, design_p, plot = FALSE)
fit_p <- eBayes(lmFit(v_p, design_p), robust = TRUE)
de_paired <- tidy_tt(fit_p, coef = "groupNormal")    # = Normal - Tumor within patient
wcsv(de_paired, file.path(dirs["de"], "DE_Normal_vs_Tumor_sensitivity_paired72_all_genes.csv"))

cmp <- data.frame(gene = de$gene, logFC_primary = de$logFC, t_primary = de$t, FDR_primary = de$adj.P.Val)
cmp$logFC_unblocked <- de_naive$logFC[match(cmp$gene, de_naive$gene)]
cmp$t_unblocked     <- de_naive$t[match(cmp$gene, de_naive$gene)]
cmp$logFC_paired    <- de_paired$logFC[match(cmp$gene, de_paired$gene)]
cmp$t_paired        <- de_paired$t[match(cmp$gene, de_paired$gene)]
cmp$FDR_paired      <- de_paired$adj.P.Val[match(cmp$gene, de_paired$gene)]
wcsv(cmp, file.path(dirs["de"], "DE_model_comparison_per_gene.csv"))
de_summary <- data.frame(
  model = c("PRIMARY patient-blocked (all samples)", "unblocked (all samples)", "paired (72 pairs)"),
  n_samples = c(ncol(v), ncol(v_naive), ncol(v_p)),
  genes_tested = c(nrow(de), nrow(de_naive), nrow(de_paired)),
  FDR05 = c(sum(de$significant), sum(de_naive$significant), sum(de_paired$significant)),
  FDR05_absLFC1_higher_in_Normal = c(sum(de$strong & de$logFC > 0), sum(de_naive$strong & de_naive$logFC > 0),
                                     sum(de_paired$strong & de_paired$logFC > 0)),
  FDR05_absLFC1_higher_in_Tumor = c(sum(de$strong & de$logFC < 0), sum(de_naive$strong & de_naive$logFC < 0),
                                    sum(de_paired$strong & de_paired$logFC < 0)),
  cor_logFC_with_primary = c(1, cor(cmp$logFC_primary, cmp$logFC_unblocked, use = "c"),
                             cor(cmp$logFC_primary, cmp$logFC_paired, use = "c")),
  intra_patient_correlation = c(dc2$consensus.correlation, NA, NA))
wcsv(de_summary, file.path(dirs["de"], "DE_summary_by_model.csv")); print(de_summary)
save_gg(ggplot(cmp, aes(logFC_primary, logFC_paired)) + geom_point(size = .3, alpha = .3) +
          geom_abline(colour = "red", linetype = 2) + theme_bw() +
          labs(x = "logFC Normal - Tumor, primary (all samples, blocked)", y = "logFC Normal - Tumor, paired 72",
               title = "Primary vs paired-only DE"), file.path(dirs["de"], "logFC_primary_vs_paired.png"), 6, 6)

###############################################################################
## 3. GSEA on the DE ranking (GO BP, KEGG, Hallmark)
###############################################################################
# Deviations from the gencore tutorial (deliberate):
#  * ranking metric = limma moderated t (accounts for variance) instead of raw log2FC;
#    log2FC is still used to colour genes in cnetplot / heatplot / pathview.
#  * pAdjustMethod = "BH" (tutorial: "none"; invalid with thousands of terms). All terms are stored
#    (pvalueCutoff = 1); plots show only FDR < 0.05 terms (or top terms, flagged in the title).
#  * nPerm is deprecated: default multilevel method, eps = 0 for exact small p-values; seed = TRUE.
#  * minGSSize 15 / maxGSSize 500.
msg("GSEA (DE ranking)")
get_msig <- function(collection, subcollection = NULL) {
  x <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = collection, subcollection = subcollection),
                error = function(e) NULL)
  if (is.null(x)) x <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", category = collection, subcategory = subcollection),
                                error = function(e) NULL)
  if (!is.null(x) && !"ncbi_gene" %in% names(x) && "entrez_gene" %in% names(x)) x$ncbi_gene <- x$entrez_gene
  x
}
msig_H <- get_msig("H")
msig_K <- get_msig("C2", "CP:KEGG_LEGACY")
if (is.null(msig_K) || nrow(msig_K) == 0) msig_K <- get_msig("C2", "CP:KEGG")
t2g <- function(m, id = "ncbi_gene") unique(data.frame(term = m$gs_name, gene = as.character(m[[id]])))
sets_sym <- function(m) split(m$gene_symbol, m$gs_name)

map_entrez <- function(stat) {      # stat named by SYMBOL -> named by ENTREZID, deduplicated, sorted
  m <- suppressMessages(suppressWarnings(bitr(names(stat), "SYMBOL", "ENTREZID", OrgDb = org.Hs.eg.db)))
  m <- m[!duplicated(m$SYMBOL), ]
  out <- stat[m$SYMBOL]; names(out) <- m$ENTREZID
  out <- out[is.finite(out)]
  out <- out[order(-abs(out))]; out <- out[!duplicated(names(out))]
  sort(out, decreasing = TRUE)
}

run_gsea_set <- function(gl) {
  res <- list()
  set.seed(seed)
  res$GO_BP <- tryCatch(gseGO(geneList = gl, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP",
                              minGSSize = 15, maxGSSize = 500, pvalueCutoff = 1, pAdjustMethod = "BH",
                              eps = 0, seed = TRUE, verbose = FALSE),
                        error = function(e) { message("   gseGO failed: ", conditionMessage(e)); NULL })
  set.seed(seed)
  res$KEGG <- tryCatch(gseKEGG(geneList = gl, organism = "hsa", keyType = "ncbi-geneid", minGSSize = 15,
                               maxGSSize = 500, pvalueCutoff = 1, pAdjustMethod = "BH", eps = 0,
                               seed = TRUE, verbose = FALSE),
                       error = function(e) { message("   gseKEGG (online) failed: ", conditionMessage(e)); NULL })
  if (is.null(res$KEGG) && !is.null(msig_K)) {
    message("   -> falling back to MSigDB KEGG_LEGACY via GSEA()")
    set.seed(seed)
    res$KEGG <- tryCatch(GSEA(gl, TERM2GENE = t2g(msig_K), minGSSize = 15, maxGSSize = 500, pvalueCutoff = 1,
                              pAdjustMethod = "BH", eps = 0, seed = TRUE, verbose = FALSE), error = function(e) NULL)
  }
  set.seed(seed)
  res$Hallmark <- if (is.null(msig_H)) NULL else
    tryCatch(GSEA(gl, TERM2GENE = t2g(msig_H), minGSSize = 15, maxGSSize = 500, pvalueCutoff = 1,
                  pAdjustMethod = "BH", eps = 0, seed = TRUE, verbose = FALSE),
             error = function(e) { message("   Hallmark GSEA failed: ", conditionMessage(e)); NULL })
  res
}

readable <- function(g) tryCatch(setReadable(g, OrgDb = org.Hs.eg.db, keyType = "ENTREZID"), error = function(e) g)
# keep only the n leading-edge genes with largest |fc| per term so net plots / heatplots stay legible
trim_core <- function(g, fc, n = 20) {
  g@result$core_enrichment <- vapply(strsplit(g@result$core_enrichment, "/"), function(ids)
    paste(head(ids[order(-abs(fc[ids]))], n), collapse = "/"), character(1))
  g
}

# top n terms per NES sign (so maps / networks show both directions, not only the stronger side)
balanced <- function(g, n) {
  r <- g@result
  keep <- c(head(which(r$NES > 0), n), head(which(r$NES < 0), n))
  g@result <- r[sort(keep), , drop = FALSE]
  g
}

plot_gsea <- function(gse, name, dir, fc, lab_pos, lab_neg, title_prefix, col_pos, col_neg, pathview_fc = NULL) {
  if (is.null(gse) || nrow(gse@result) == 0) { message("   no GSEA result for ", name); return(invisible()) }
  res <- gse@result
  tab <- as.data.frame(readable(gse))
  tab$direction <- ifelse(tab$NES > 0, lab_pos, lab_neg)
  wcsv(tab, file.path(dir, paste0(name, "_all_terms.csv")))
  wcsv(tab[tab$p.adjust < fdr_cut, ], file.path(dir, paste0(name, "_FDR05.csv")))
  nsig <- sum(res$p.adjust < fdr_cut, na.rm = TRUE)
  g <- gse
  if (nsig > 0) g@result <- res[res$p.adjust < fdr_cut, , drop = FALSE]
  g@result <- g@result[order(g@result$p.adjust, -abs(g@result$NES)), , drop = FALSE]
  note <- if (nsig > 0) sprintf("%d terms FDR<%.2g", nsig, fdr_cut) else "NO term FDR<0.05: top terms by p shown"
  ttl <- paste0(title_prefix, " - ", name)
  sub <- sprintf("NES>0: %s | NES<0: %s | %s", lab_pos, lab_neg, note)
  gr <- readable(g)
  facet_lab <- as_labeller(c(activated = paste("NES>0:", lab_pos), suppressed = paste("NES<0:", lab_neg)))
  div_col  <- scale_colour_gradient2(low = col_neg, mid = "grey90", high = col_pos, midpoint = 0)
  div_fill <- scale_fill_gradient2(low = col_neg, mid = "grey90", high = col_pos, midpoint = 0)
  mar <- theme(plot.margin = margin(10, 10, 10, 25))

  # 1) dotplot split by sign (tutorial: dotplot(gse, showCategory=10, split=".sign") + facet_grid(.~.sign))
  save_gg(dotplot(gr, showCategory = 10, split = ".sign", label_format = 50) +
            facet_grid(. ~ .sign, labeller = facet_lab) + labs(title = ttl, subtitle = sub),
          file.path(dir, paste0(name, "_dotplot.png")), 12, 8)
  # 2) enrichment map (top 15 terms per direction), coloured by NES
  gb <- balanced(gr, 15)
  if (nrow(gb@result) >= 2) {
    pt <- tryCatch(pairwise_termsim(gb, showCategory = nrow(gb@result)), error = function(e) NULL)
    if (!is.null(pt)) {
      p_em <- tryCatch(suppressMessages(emapplot(pt, showCategory = nrow(gb@result), color = "NES") + div_col + div_fill),
                       error = function(e) emapplot(pt, showCategory = nrow(gb@result)))
      save_gg(p_em + mar + labs(title = paste(ttl, "enrichment map (top 15 terms per direction)"), subtitle = sub),
              file.path(dir, paste0(name, "_emapplot.png")), 12, 10)
    }
  }
  # 3) gene-concept network ("net plot"): top 3 terms per direction, 15 leading-edge genes each
  gt <- readable(trim_core(balanced(g, 3), fc, 15))
  save_gg(suppressMessages(cnetplot(gt, showCategory = nrow(gt@result), foldChange = fc, node_label = "all") + div_col) + mar +
            labs(title = paste(ttl, "gene-concept network"), colour = "fold change",
                 subtitle = paste0(sub, "\nTop 3 terms per direction; 15 leading-edge genes with largest |fold change| per term")),
          file.path(dir, paste0(name, "_cnetplot.png")), 13, 11)
  # 4) heatplot (top 4 terms per direction, 15 leading-edge genes each)
  gh <- readable(trim_core(balanced(g, 4), fc, 15))
  save_gg(suppressMessages(heatplot(gh, showCategory = nrow(gh@result), foldChange = fc, label_format = 50) + div_fill) +
            labs(title = ttl, subtitle = paste0(sub, " | 15 leading-edge genes per term")),
          file.path(dir, paste0(name, "_heatplot.png")), 18, 7)
  # 5) ridgeplot (top 10 per direction)
  if (requireNamespace("ggridges", quietly = TRUE))
    save_gg(ridgeplot(balanced(gr, 10), showCategory = 20, label_format = 50) + labs(title = ttl, subtitle = sub, x = "ranking statistic of core genes"),
            file.path(dir, paste0(name, "_ridgeplot.png")), 10, 10)
  # 6) tutorial-style gseaplot of the top term, and gseaplot2 for the top term in each direction
  safe_png(file.path(dir, paste0(name, "_gseaplot_top_term.png")),
           gseaplot(gr, by = "all", geneSetID = 1, title = gr@result$Description[1]), 8, 7)
  up <- gr@result$ID[gr@result$NES > 0][1]; dn <- gr@result$ID[gr@result$NES < 0][1]
  if (!is.na(up)) safe_png(file.path(dir, paste0(name, "_gseaplot2_top_", gsub("\\W", "", lab_pos), ".png")),
                           gseaplot2(gr, geneSetID = up, title = paste(gr@result[up, "Description"], "-", lab_pos), pvalue_table = TRUE), 9, 7)
  if (!is.na(dn)) safe_png(file.path(dir, paste0(name, "_gseaplot2_top_", gsub("\\W", "", lab_neg), ".png")),
                           gseaplot2(gr, geneSetID = dn, title = paste(gr@result[dn, "Description"], "-", lab_neg), pvalue_table = TRUE), 9, 7)
  # 7) pathview: top 3 significant non-disease KEGG maps (hsa05xxx = "Human Diseases" maps are skipped)
  #    + the "Renal cell carcinoma" map hsa05211. Needs real KEGG ids (online gseKEGG) and internet.
  if (!is.null(pathview_fc) && run_pathview && any(grepl("^hsa\\d+$", gr@result$ID))) {
    ids <- gr@result$ID[grepl("^hsa\\d+$", gr@result$ID) & !grepl("^hsa05", gr@result$ID)]
    ids <- unique(c(head(ids, 3), "hsa05211"))
    pv_dir <- file.path(dir, "pathview"); dir.create(pv_dir, showWarnings = FALSE)
    old <- setwd(pv_dir); on.exit(setwd(old), add = TRUE)
    for (id in ids) tryCatch(suppressMessages(pathview::pathview(
      gene.data = pathview_fc, pathway.id = id, species = "hsa", out.suffix = "Normal_vs_Tumor_log2FC",
      limit = list(gene = 3, cpd = 1), low = list(gene = grp_cols[["Tumor"]], cpd = "blue"),
      mid = list(gene = "grey90", cpd = "grey90"), high = list(gene = grp_cols[["Normal"]], cpd = "yellow"))),
      error = function(e) message("   pathview ", id, " failed: ", conditionMessage(e)))
    setwd(old)
  }
  invisible(gr)
}

rank_de <- map_entrez(setNames(de$t, de$gene))        # ranking: moderated t (Normal - Tumor)
fc_de   <- map_entrez(setNames(de$logFC, de$gene))    # colouring: log2FC (Normal - Tumor)
wcsv(data.frame(ENTREZID = names(rank_de), t = rank_de), file.path(dirs["gsea"], "ranked_gene_list_t_Normal_vs_Tumor.csv"))
msg(sprintf("  ranked list: %d Entrez genes", length(rank_de)))
gsea_de <- run_gsea_set(rank_de)
saveRDS(gsea_de, file.path(dirs["gsea"], "GSEA_Normal_vs_Tumor_objects.rds"))
for (nm in names(gsea_de)) {
  plot_gsea(gsea_de[[nm]], nm, file.path(dirs["gsea"], nm), fc_de, lab_N, lab_T, "Normal vs Tumor GSEA",
            col_pos = grp_cols[["Normal"]], col_neg = grp_cols[["Tumor"]], pathview_fc = if (nm == "KEGG") fc_de else NULL)
}

###############################################################################
## 4. Gene-level expression comparison Normal vs Tumor
###############################################################################
msg("Gene-level comparison plots")
de$neglog10FDR <- -log10(pmax(de$adj.P.Val, 1e-300))
de$cls <- ifelse(de$strong, de$direction, "n.s. / |logFC|<1")
lab_genes <- c(head(de$gene[de$strong & de$logFC > 0], 15), head(de$gene[de$strong & de$logFC < 0], 15))
vol_cols <- setNames(c(grp_cols[["Normal"]], grp_cols[["Tumor"]], "grey70"), c(lab_N, lab_T, "n.s. / |logFC|<1"))
save_gg(ggplot(de, aes(logFC, neglog10FDR, colour = cls)) + geom_point(size = .5, alpha = .5) +
          geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = 2, colour = "grey50") +
          geom_hline(yintercept = -log10(fdr_cut), linetype = 2, colour = "grey50") +
          geom_text_repel(data = de[de$gene %in% lab_genes, ], aes(label = gene), size = 3, max.overlaps = 50,
                          colour = "black", min.segment.length = 0) +
          scale_colour_manual(values = vol_cols) + theme_bw() +
          labs(x = "log2 fold change (Normal - Tumor)", y = "-log10(BH FDR)", colour = NULL,
               title = "TCGA-KIRC: Normal vs Tumor (patient-blocked limma-voom)",
               subtitle = sprintf("%d genes higher in Normal, %d higher in Tumor (FDR<%.2g, |logFC|>=%g)",
                                  sum(de$strong & de$logFC > 0), sum(de$strong & de$logFC < 0), fdr_cut, lfc_cut)),
        file.path(dirs["expr"], "volcano_Normal_vs_Tumor.png"), 9, 7)
save_gg(ggplot(de, aes(AveExpr, logFC, colour = cls)) + geom_point(size = .4, alpha = .5) +
          geom_hline(yintercept = 0) + scale_colour_manual(values = vol_cols) + theme_bw() +
          labs(x = "average log2 CPM", y = "log2FC (Normal - Tumor)", colour = NULL, title = "MA plot"),
        file.path(dirs["expr"], "MA_Normal_vs_Tumor.png"), 8, 6)

top_up <- head(de$gene[de$strong & de$logFC > 0], 25); top_dn <- head(de$gene[de$strong & de$logFC < 0], 25)
hm_genes <- c(top_up, top_dn)
ord <- order(meta$group, meta$paired)
ann_col <- data.frame(group = meta$group, paired = ifelse(meta$paired, "yes", "no"), row.names = meta$sample_id)
ann_row <- data.frame(direction = ifelse(hm_genes %in% top_up, lab_N, lab_T), row.names = hm_genes)
ann_cols <- list(group = grp_cols, paired = c(yes = "black", no = "grey85"),
                 direction = setNames(c(grp_cols[["Normal"]], grp_cols[["Tumor"]]), c(lab_N, lab_T)))
safe_png(file.path(dirs["expr"], "heatmap_top50_DE_genes.png"),
         pheatmap(zrows(v$E[hm_genes, ord]), cluster_cols = FALSE, show_colnames = FALSE, annotation_col = ann_col,
                  annotation_row = ann_row, annotation_colors = ann_cols, fontsize_row = 7,
                  gaps_col = sum(meta$group == "Normal"),
                  main = "Top 25 + 25 DE genes (voom logCPM, row z-score)"), 11, 9)
wcsv(data.frame(gene = hm_genes, v$E[hm_genes, ], check.names = FALSE), file.path(dirs["expr"], "heatmap_top50_DE_genes_logCPM.csv"))

box_genes <- c(head(top_up, 6), head(top_dn, 6))
long <- do.call(rbind, lapply(box_genes, function(g) data.frame(gene = g, expr = v$E[g, ], group = meta$group,
                                                               patient = meta$patient_id, paired = meta$paired)))
long$gene <- factor(long$gene, levels = box_genes)
save_gg(ggplot(long, aes(group, expr, fill = group)) + geom_violin(alpha = .3, colour = NA) +
          geom_boxplot(width = .25, outlier.shape = NA, alpha = .7) + geom_jitter(width = .15, size = .3, alpha = .3) +
          facet_wrap(~gene, scales = "free_y", ncol = 6) + scale_fill_manual(values = grp_cols) + theme_bw() +
          theme(legend.position = "none") +
          labs(y = "voom log2 CPM", x = NULL, title = "Top 6 genes higher in Normal (row 1) and higher in Tumor (row 2)"),
        file.path(dirs["expr"], "boxplots_top12_DE_genes.png"), 14, 6.5)
save_gg(ggplot(long[long$paired, ], aes(group, expr, group = patient)) + geom_line(alpha = .25) +
          geom_point(aes(colour = group), size = .6) + facet_wrap(~gene, scales = "free_y", ncol = 6) +
          scale_colour_manual(values = grp_cols) + theme_bw() + theme(legend.position = "none") +
          labs(y = "voom log2 CPM", x = NULL, title = "Same genes in the 72 matched Normal/Tumor pairs"),
        file.path(dirs["expr"], "paired_lines_top12_DE_genes.png"), 14, 6.5)

###############################################################################
## 5. Pathway (gene-set) scores per sample: Normal vs Tumor
###############################################################################
msg("Pathway scores (", pathway_score_method, ")")
score_sets <- function(expr, sets) {
  sets <- lapply(sets, function(s) intersect(unique(s), rownames(expr)))
  sets <- sets[lengths(sets) >= 10]
  prm <- if (pathway_score_method == "ssgsea") ssgseaParam(expr, sets, minSize = 10, maxSize = 500) else
    gsvaParam(expr, sets, kcdf = "Gaussian", minSize = 10, maxSize = 500)
  as.matrix(gsva(prm, verbose = FALSE))
}
score_collections <- list(Hallmark = if (!is.null(msig_H)) sets_sym(msig_H))
if (include_kegg_scores && !is.null(msig_K)) score_collections$KEGG_LEGACY <- sets_sym(msig_K)
score_res <- list()
for (cn in names(score_collections)) {
  if (is.null(score_collections[[cn]])) next
  sc <- score_sets(logcpm, score_collections[[cn]])
  wcsv(data.frame(pathway = rownames(sc), sc, check.names = FALSE), file.path(dirs["score"], paste0(cn, "_scores_per_sample.csv")))
  dcs <- est_dupcor(sc, max_rows = NULL)
  fs <- eBayes(contrasts.fit(lmFit(sc, design, block = block, correlation = dcs$consensus.correlation), contr))
  tt <- topTable(fs, number = Inf, sort.by = "P")
  tt$pathway <- rownames(tt); tt$direction <- ifelse(tt$logFC > 0, lab_N, lab_T)
  tt <- tt[, c("pathway", setdiff(names(tt), "pathway"))]
  wcsv(tt, file.path(dirs["score"], paste0(cn, "_score_limma_Normal_vs_Tumor.csv")))
  score_res[[cn]] <- list(scores = sc, tt = tt)
  short <- function(x) gsub("_", " ", sub("^(HALLMARK|KEGG)_", "", x))

  hm_p <- if (cn == "Hallmark") rownames(sc) else head(tt$pathway, 40)
  safe_png(file.path(dirs["score"], paste0(cn, "_score_heatmap.png")),
           pheatmap(zrows(sc[hm_p, ord]), cluster_cols = FALSE, show_colnames = FALSE, annotation_col = ann_col,
                    annotation_colors = ann_cols[c("group", "paired")], labels_row = short(hm_p), fontsize_row = 7,
                    gaps_col = sum(meta$group == "Normal"),
                    main = sprintf("%s %s scores (row z-score)%s", cn, toupper(pathway_score_method),
                                   if (cn == "Hallmark") "" else ", top 40 by limma p")), 11, 10)
  bp <- head(tt, if (cn == "Hallmark") nrow(tt) else 30)
  bp$label <- factor(short(bp$pathway), levels = short(bp$pathway)[order(bp$t)])
  bp$sig <- ifelse(bp$adj.P.Val < fdr_cut, "FDR<0.05", "n.s.")
  save_gg(ggplot(bp, aes(t, label, fill = direction, alpha = sig)) + geom_col() +
            scale_fill_manual(values = setNames(c(grp_cols[["Normal"]], grp_cols[["Tumor"]]), c(lab_N, lab_T))) +
            scale_alpha_manual(values = c("FDR<0.05" = 1, "n.s." = .35)) + theme_bw() +
            labs(x = "limma moderated t (Normal - Tumor)", y = NULL, fill = NULL, alpha = NULL,
                 title = sprintf("%s pathway scores: Normal vs Tumor%s", cn, if (cn == "Hallmark") "" else " (top 30)")),
          file.path(dirs["score"], paste0(cn, "_score_t_barplot.png")), 9, if (cn == "Hallmark") 10 else 8)
  top12 <- head(tt$pathway, 12)
  ls_ <- do.call(rbind, lapply(top12, function(pw) data.frame(pathway = short(pw), score = sc[pw, ], group = meta$group)))
  ls_$pathway <- factor(ls_$pathway, levels = short(top12))
  save_gg(ggplot(ls_, aes(group, score, fill = group)) + geom_violin(alpha = .3, colour = NA) +
            geom_boxplot(width = .25, outlier.shape = NA, alpha = .7) + geom_jitter(width = .15, size = .3, alpha = .3) +
            facet_wrap(~pathway, scales = "free_y", ncol = 4, labeller = label_wrap_gen(30)) +
            scale_fill_manual(values = grp_cols) + theme_bw() + theme(legend.position = "none") +
            labs(x = NULL, y = paste(toupper(pathway_score_method), "score"), title = paste("Top 12", cn, "pathways by limma p")),
          file.path(dirs["score"], paste0(cn, "_score_boxplots_top12.png")), 12, 9)
}

###############################################################################
## 6. Survival (overall survival, primary tumours, one per patient)
###############################################################################
msg("Survival: clinical data")
clin_cache <- file.path(dirs["cache"], "clinical_raw.csv")
clin_raw <- NULL; clin_source <- NA
if (file.exists(clin_cache)) { clin_raw <- data.table::fread(clin_cache, data.table = FALSE); clin_source <- "own cache" }
if (is.null(clin_raw)) {
  clin_raw <- tryCatch(TCGAbiolinks::GDCquery_clinic(project = "TCGA-KIRC", type = "clinical"),
                       error = function(e) { message("   GDCquery_clinic failed: ", conditionMessage(e)); NULL })
  if (!is.null(clin_raw)) {
    clin_source <- "GDCquery_clinic"
    lc <- vapply(clin_raw, is.list, logical(1)); clin_raw[lc] <- lapply(clin_raw[lc], function(x) vapply(x, paste, "", collapse = ";"))
    wcsv(clin_raw, clin_cache)
  }
}
if (is.null(clin_raw) && file.exists(archive_clinical)) {
  clin_raw <- data.table::fread(archive_clinical, data.table = FALSE); clin_source <- "archived clinical_raw.csv" }
if (is.null(clin_raw)) {
  clin_raw <- as.data.frame(colData(se)); clin_raw$treatments <- NULL; clin_source <- "colData(SE)" }
msg("  clinical source: ", clin_source, " (", nrow(clin_raw), " rows)")

num <- function(x) suppressWarnings(as.numeric(as.character(x)))
pick <- function(df, cands) { cc <- intersect(cands, names(df)); if (length(cc)) df[[cc[1]]] else rep(NA, nrow(df)) }
collapse_stage <- function(x) {   # "Stage IIIA" -> "Stage III" etc.; "not reported"/"Stage X" -> NA
  s <- sub("^STAGE\\s*", "", toupper(trimws(as.character(x))))
  out <- ifelse(grepl("^IV", s), "Stage IV", ifelse(grepl("^III", s), "Stage III",
           ifelse(grepl("^II", s), "Stage II", ifelse(grepl("^I", s), "Stage I", NA))))
  factor(out, levels = c("Stage I", "Stage II", "Stage III", "Stage IV"))
}
collapse_grade <- function(x) {   # G1 (n~14) merged with G2; GX/NA -> NA
  g <- toupper(trimws(as.character(x)))
  factor(ifelse(g %in% c("G1", "G2"), "G1-G2", ifelse(g %in% c("G3", "G4"), g, NA)), levels = c("G1-G2", "G3", "G4"))
}
pid_src <- pick(clin_raw, c("submitter_id", "bcr_patient_barcode", "patient"))
vs <- tolower(trimws(as.character(pick(clin_raw, c("vital_status")))))
age_days <- num(pick(clin_raw, c("age_at_diagnosis")))
age_idx  <- num(pick(clin_raw, c("age_at_index")))
clin <- data.frame(
  patient_id = substr(as.character(pid_src), 1, 12),
  vital_status = vs,
  OS_event = ifelse(vs == "dead", 1L, ifelse(vs == "alive", 0L, NA_integer_)),
  days_to_death = num(pick(clin_raw, c("days_to_death"))),
  days_to_last_follow_up = num(pick(clin_raw, c("days_to_last_follow_up"))),
  # GDC age_at_diagnosis is in DAYS; age_at_index is in years (used only if the former is missing)
  age_years = ifelse(!is.na(age_days), age_days / 365.25, age_idx),
  sex = factor(tolower(as.character(pick(clin_raw, c("sex_at_birth", "gender")))), levels = c("female", "male")),
  stage_raw = as.character(pick(clin_raw, c("ajcc_pathologic_stage", "tumor_stage", "ajcc_clinical_stage"))),
  grade_raw = as.character(pick(clin_raw, c("tumor_grade"))))
# OS: dead -> days_to_death; alive -> days_to_last_follow_up (censored). Dead without days_to_death -> NA.
clin$OS_days <- ifelse(clin$OS_event == 1, clin$days_to_death, ifelse(clin$OS_event == 0, clin$days_to_last_follow_up, NA))
clin$stage <- collapse_stage(clin$stage_raw); clin$grade <- collapse_grade(clin$grade_raw)
clin$age10 <- clin$age_years / 10
clin_qc <- data.frame(check = c("rows", "duplicated patient rows", "dead", "alive",
                                "dead with missing days_to_death", "dead with follow-up > death (inconsistent)",
                                "alive with follow-up <= 0 (no information, excluded)", "dead at day 0 (kept)",
                                "median age (years)", "stage missing", "grade missing/GX"),
                      value = c(nrow(clin), sum(duplicated(clin$patient_id)), sum(clin$OS_event == 1, na.rm = TRUE),
                                sum(clin$OS_event == 0, na.rm = TRUE), sum(clin$OS_event == 1 & is.na(clin$days_to_death), na.rm = TRUE),
                                sum(clin$OS_event == 1 & clin$days_to_last_follow_up > clin$days_to_death, na.rm = TRUE),
                                sum(clin$OS_event == 0 & clin$OS_days <= 0, na.rm = TRUE),
                                sum(clin$OS_event == 1 & clin$OS_days == 0, na.rm = TRUE),
                                round(median(clin$age_years, na.rm = TRUE), 1), sum(is.na(clin$stage)), sum(is.na(clin$grade))))
print(clin_qc); wcsv(clin_qc, file.path(dirs["surv"], "clinical_QC.csv"))
clin <- clin[!is.na(clin$OS_event) & !is.na(clin$OS_days) & !(clin$OS_event == 0 & clin$OS_days <= 0) & clin$OS_days >= 0, ]
clin <- clin[order(clin$patient_id, is.na(clin$stage)), ]; clin <- clin[!duplicated(clin$patient_id), ]
clin$OS_years <- clin$OS_days / 365.25

# Cohort: one primary tumour per patient + complete covariates (same patients for every model)
tm <- meta[meta$group == "Tumor", ]
coh <- merge(tm[, c("sample_id", "patient_id")], clin, by = "patient_id")
covars <- c("age10", "sex", "stage", if (adjust_for_grade) "grade")
covars <- covars[vapply(covars, function(cv) length(unique(na.omit(coh[[cv]]))) > 1, logical(1))]
n_before <- nrow(coh)
coh <- coh[complete.cases(coh[, c("OS_days", "OS_event", covars)]), ]
for (cv in intersect(c("sex", "stage", "grade"), covars)) coh[[cv]] <- droplevels(coh[[cv]])
rownames(coh) <- coh$sample_id
wcsv(coh, file.path(dirs["surv"], "survival_cohort_clinical.csv"))
msg(sprintf("  OS cohort: %d tumours with OS (%d dropped for missing covariates); %d deaths; covariates: %s",
            n_before, n_before - nrow(coh), sum(coh$OS_event), paste(covars, collapse = ", ")))

# Tumour-only expression: filterByExpr on tumours (gene expressed in ~70% of tumours), TMM, logCPM
dge_t <- DGEList(counts_sym[, coh$sample_id], genes = gene_annot)
dge_t <- dge_t[filterByExpr(dge_t), , keep.lib.sizes = FALSE]
dge_t <- normLibSizes(dge_t)
lc_t <- cpm(dge_t, log = TRUE, prior.count = 2)
lc_t <- lc_t[apply(lc_t, 1, sd) > 0, ]
msg(sprintf("  tumour logCPM: %d expressed genes", nrow(lc_t)))

# Clinical-only model (sanity check: stage and grade should be strongly prognostic)
f_clin <- as.formula(paste("Surv(OS_days, OS_event) ~", paste(covars, collapse = " + ")))
cfit <- coxph(f_clin, data = coh)
sc_ <- summary(cfit)
wcsv(data.frame(term = rownames(sc_$coefficients), HR = sc_$conf.int[, 1], CI_low = sc_$conf.int[, 3],
                CI_high = sc_$conf.int[, 4], p = sc_$coefficients[, 5]), file.path(dirs["surv"], "Cox_clinical_only_model.csv"))
safe_png(file.path(dirs["surv"], "KM_by_stage.png"),
         ggsurvplot(survfit(Surv(OS_years, OS_event) ~ stage, data = coh), data = coh, pval = TRUE, risk.table = TRUE,
                    xlab = "Years", title = "OS by AJCC pathologic stage (sanity check)", legend.labs = levels(coh$stage)), 8, 7)

# Per-feature Cox: each model fitted ONCE (adjusted and unadjusted), everything collected in one pass.
# survival::coxph.fit on a pre-built design matrix is ~5x faster than coxph(formula); results are
# identical (checked against coxph() for the first feature below).
Xcov <- model.matrix(as.formula(paste("~", paste(covars, collapse = " + "))), data = coh)[, -1, drop = FALSE]
ysurv <- Surv(coh$OS_days, coh$OS_event)
ctrl <- coxph.control()
fit_one <- function(z, X) {
  x <- cbind(z = z, X)
  warned <- FALSE   # e.g. "Loglik converged before variable 1; coefficient may be infinite" -> flagged
  f <- withCallingHandlers(
    tryCatch(coxph.fit(x, ysurv, strata = NULL, offset = NULL, init = NULL, control = ctrl, weights = NULL,
                       method = "efron", rownames = NULL), error = function(e) NULL),
    warning = function(w) { warned <<- TRUE; invokeRestart("muffleWarning") })
  if (is.null(f) || is.null(f$var)) return(c(NA, NA, NA))
  c(beta = f$coefficients[1], se = sqrt(f$var[1, 1]), iter = if (warned) Inf else f$iter)
}
cox_features <- function(M, label) {   # M: features x samples (samples in coh order)
  M <- M[, coh$sample_id, drop = FALSE]
  n <- nrow(M); out <- matrix(NA_real_, n, 5, dimnames = list(rownames(M), c("beta", "se", "iter", "beta_unadj", "se_unadj")))
  t0 <- Sys.time()
  for (i in seq_len(n)) {
    z <- as.numeric(scale(M[i, ]))   # HR per 1 SD of expression / score
    out[i, 1:3] <- fit_one(z, Xcov)
    out[i, 4:5] <- fit_one(z, NULL)[1:2]
    if (i %% 2000 == 0) msg(sprintf("    %s: %d / %d (%.1f min)", label, i, n, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  r <- data.frame(feature = rownames(M), n = nrow(coh), events = sum(coh$OS_event),
                  HR_per_SD = exp(out[, "beta"]), CI_low = exp(out[, "beta"] - 1.96 * out[, "se"]),
                  CI_high = exp(out[, "beta"] + 1.96 * out[, "se"]), wald_z = out[, "beta"] / out[, "se"])
  r$p_value <- 2 * pnorm(-abs(r$wald_z)); r$FDR <- p.adjust(r$p_value, "BH")
  r$HR_unadj <- exp(out[, "beta_unadj"]); r$wald_z_unadj <- out[, "beta_unadj"] / out[, "se_unadj"]
  r$p_unadj <- 2 * pnorm(-abs(r$wald_z_unadj)); r$FDR_unadj <- p.adjust(r$p_unadj, "BH")
  r$converged <- out[, "iter"] < ctrl$iter.max & is.finite(r$wald_z)
  r$direction <- ifelse(r$HR_per_SD > 1, "higher -> worse OS", "higher -> better OS")
  r[order(r$p_value), ]
}
# check fast fit against coxph()
chk_g <- rownames(lc_t)[1]; coh$z_chk <- as.numeric(scale(lc_t[chk_g, coh$sample_id]))
ref <- coef(coxph(as.formula(paste("Surv(OS_days, OS_event) ~ z_chk +", paste(covars, collapse = " + "))), data = coh))[["z_chk"]]
fast <- fit_one(coh$z_chk, Xcov)[[1]]
stopifnot(abs(ref - fast) < 1e-6); coh$z_chk <- NULL

genes_cox <- rownames(lc_t)
if (test_mode) { set.seed(seed); genes_cox <- sort(sample(genes_cox, min(n_test_genes, length(genes_cox)))) }
msg(sprintf("  per-gene Cox on %d genes%s", length(genes_cox), if (test_mode) " (TEST MODE)" else ""))
cox_g <- cox_features(lc_t[genes_cox, , drop = FALSE], "genes")
names(cox_g)[1] <- "gene"
wcsv(cox_g, file.path(dirs["surv"], "OS_gene_Cox_adjusted_and_unadjusted_all.csv"))
wcsv(cox_g[which(cox_g$FDR < fdr_cut), ], file.path(dirs["surv"], "OS_gene_Cox_adjusted_FDR05.csv"))
cox_count <- data.frame(
  model = c("unadjusted", paste("adjusted for", paste(covars, collapse = " + "))),
  genes_tested = nrow(cox_g),
  FDR05 = c(sum(cox_g$FDR_unadj < fdr_cut, na.rm = TRUE), sum(cox_g$FDR < fdr_cut, na.rm = TRUE)),
  FDR05_worse_OS = c(sum(cox_g$FDR_unadj < fdr_cut & cox_g$HR_unadj > 1, na.rm = TRUE), sum(cox_g$FDR < fdr_cut & cox_g$HR_per_SD > 1, na.rm = TRUE)),
  FDR05_better_OS = c(sum(cox_g$FDR_unadj < fdr_cut & cox_g$HR_unadj < 1, na.rm = TRUE), sum(cox_g$FDR < fdr_cut & cox_g$HR_per_SD < 1, na.rm = TRUE)),
  not_converged = sum(!cox_g$converged))
print(cox_count); wcsv(cox_count, file.path(dirs["surv"], "OS_gene_Cox_FDR05_counts_unadjusted_vs_adjusted.csv"))

forest <- function(r, idcol, file, title, n = 30) {
  r <- head(r[is.finite(r$HR_per_SD), ], n)
  r$lab <- factor(r[[idcol]], levels = rev(r[[idcol]]))
  save_gg(ggplot(r, aes(HR_per_SD, lab, colour = direction)) + geom_vline(xintercept = 1, linetype = 2) +
            geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = .25, orientation = "y") + geom_point(size = 2) +
            scale_x_log10() + scale_colour_manual(values = c("higher -> worse OS" = "#D7191C", "higher -> better OS" = "#2C7BB6")) +
            geom_text(aes(x = max(CI_high) * 1.15, label = sprintf("FDR=%.1e", FDR)), size = 2.6, colour = "black", hjust = 0) +
            expand_limits(x = max(r$CI_high) * 1.8) + theme_bw() +
            labs(x = "Adjusted HR per 1 SD (log scale)", y = NULL, colour = NULL, title = title,
                 subtitle = paste("Cox adjusted for", paste(covars, collapse = ", "), sprintf("| n=%d, deaths=%d", nrow(coh), sum(coh$OS_event)))),
          file, 9, max(5, n * 0.28))
}
forest(cox_g, "gene", file.path(dirs["surv"], "OS_gene_top30_forest.png"), "Top 30 genes associated with overall survival")

km_plot <- function(values, name, file, extra = "") {
  d <- coh; d$grp <- factor(ifelse(values[d$sample_id] > median(values[d$sample_id]), "High", "Low"), levels = c("Low", "High"))
  safe_png(file, ggsurvplot(survfit(Surv(OS_years, OS_event) ~ grp, data = d), data = d, pval = TRUE, risk.table = TRUE,
                            legend.labs = c("Low (<= median)", "High (> median)"), palette = c("#2C7BB6", "#D7191C"),
                            xlab = "Years", title = paste0(name, extra)), 7, 7)
}
ph_check <- function(M, feats, file) {
  out <- do.call(rbind, lapply(feats, function(f) {
    d <- coh; d$z <- as.numeric(scale(M[f, d$sample_id]))
    fit <- coxph(as.formula(paste("Surv(OS_days, OS_event) ~ z +", paste(covars, collapse = " + "))), data = d)
    zp <- tryCatch(cox.zph(fit)$table, error = function(e) NULL)
    if (is.null(zp)) return(NULL)
    data.frame(feature = f, p_PH_feature = zp["z", "p"], p_PH_global = zp["GLOBAL", "p"])
  }))
  if (!is.null(out)) { out$PH_violation_feature <- out$p_PH_feature < 0.05; wcsv(out, file) }
  invisible(out)
}
top_km <- head(cox_g$gene, 6)
for (g in top_km) km_plot(lc_t[g, ], g, file.path(dirs["surv"], paste0("KM_gene_", g, ".png")),
                          sprintf(" (adj. HR/SD %.2f, FDR %.1e)", cox_g$HR_per_SD[cox_g$gene == g], cox_g$FDR[cox_g$gene == g]))
ph_check(lc_t, head(cox_g$gene, 30), file.path(dirs["surv"], "OS_gene_top30_PH_check_cox.zph.csv"))

# Pathway-score Cox (Hallmark scores re-estimated on the tumour cohort only, so normals do not
# influence the GSVA kernel / scaling)
msg("  pathway-score Cox (Hallmark)")
if (!is.null(msig_H)) {
  sc_t <- score_sets(lc_t, sets_sym(msig_H))
  wcsv(data.frame(pathway = rownames(sc_t), sc_t, check.names = FALSE), file.path(dirs["surv"], "Hallmark_scores_tumour_cohort.csv"))
  cox_p <- cox_features(sc_t, "pathways"); names(cox_p)[1] <- "pathway"
  wcsv(cox_p, file.path(dirs["surv"], "OS_Hallmark_score_Cox.csv"))
  cox_p$short <- gsub("_", " ", sub("^HALLMARK_", "", cox_p$pathway))
  forest(cox_p, "short", file.path(dirs["surv"], "OS_Hallmark_score_top30_forest.png"), "Hallmark pathway scores and overall survival")
  for (pw in head(cox_p$pathway, 6)) km_plot(sc_t[pw, ], cox_p$short[cox_p$pathway == pw], file.path(dirs["surv"], paste0("KM_pathway_", pw, ".png")),
                                             sprintf(" (adj. HR/SD %.2f, FDR %.1e)", cox_p$HR_per_SD[cox_p$pathway == pw], cox_p$FDR[cox_p$pathway == pw]))
  ph_check(sc_t, head(cox_p$pathway, 30), file.path(dirs["surv"], "OS_Hallmark_score_top30_PH_check.csv"))
}

# Survival-ranked GSEA: rank = adjusted Cox Wald z (positive = higher expression -> higher hazard)
msg("  survival-ranked GSEA")
rank_os <- map_entrez(setNames(cox_g$wald_z, cox_g$gene))
if (length(rank_os) >= 500) {
  gsea_os <- run_gsea_set(rank_os)
  saveRDS(gsea_os, file.path(dirs["surv"], "survival_ranked_GSEA_objects.rds"))
  for (nm in names(gsea_os)) plot_gsea(gsea_os[[nm]], paste0("OS_", nm), file.path(dirs["surv"], "survival_ranked_GSEA"), rank_os,
                                       "higher expr -> worse OS", "higher expr -> better OS", "OS-ranked GSEA (Cox Wald z)",
                                       col_pos = "#D7191C", col_neg = "#2C7BB6")
} else msg("  (skipped: only ", length(rank_os), " ranked genes - test mode?)")

###############################################################################
## Summary + session info
###############################################################################
summ <- data.frame(metric = c("Protein-coding filter", "Gene symbols after collapsing", "Genes after filterByExpr (DE)",
                              "Tumour samples (1/patient)", "Normal samples", "Normals with matched tumour",
                              "Intra-patient correlation (dupCor)", "DE genes FDR<0.05 (primary)",
                              "Clinical source", "OS cohort patients", "OS deaths", "Cox covariates",
                              "Genes tested for OS", "Genes FDR<0.05 unadjusted", "Genes FDR<0.05 adjusted", "test_mode"),
                   value = c(protein_coding_only, nrow(counts_sym), nrow(dge), sum(meta$group == "Tumor"), sum(meta$group == "Normal"),
                             sum(meta$group == "Normal" & meta$paired), round(dc2$consensus.correlation, 3), sum(de$significant),
                             clin_source, nrow(coh), sum(coh$OS_event), paste(covars, collapse = "+"),
                             nrow(cox_g), cox_count$FDR05[1], cox_count$FDR05[2], test_mode))
print(summ); wcsv(summ, file.path(out_dir, "analysis_summary.csv"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
msg("Done. Results in: ", normalizePath(out_dir))
