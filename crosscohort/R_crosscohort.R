###############################################################################
# Cross-cohort summary: which features predict outcome across
#   TCGA-KIRC (OS), JAVELIN Renal 101 (PFS), CheckMate 025 (PFS / OS)
#
# This script does NOT refit any model. It reads the per-cohort result tables
# written by R_tcga.R, R_javelin.R and R_checkmate.R and lines them up:
#
#   01  Hallmark pathway Cox z-scores across all cohorts/arms  (heatmap + table)
#   02  Gene-level Cox z-scores: consistency across cohorts    (heatmap + table)
#   03  Replication of TCGA OS genes in each trial arm         (barplot)
#   04  Correlation of survival signals between analyses       (heatmaps)
#   05  Treatment-specific (predictive) signal: arm x feature interaction,
#       JAVELIN vs CheckMate                                   (scatter + heatmap)
#
# Run R_tcga.R, R_javelin.R and R_checkmate.R first.
#
# How to read the numbers
# - Cox z (Wald z = log HR / SE) for a 1-SD higher score/expression.
#   z > 0 (red)  = higher -> WORSE outcome (higher hazard).
#   z < 0 (blue) = higher -> BETTER outcome.
#   |z| > 1.96 is p < 0.05.
# - Combined z = weighted Stouffer z over INDEPENDENT patient groups only:
#     TCGA, JAVELIN Sunitinib, JAVELIN Avelumab+Axitinib,
#     CheckMate Everolimus, CheckMate Nivolumab   (5 groups)
#   weights = sqrt(number of events). CheckMate contributes ONE endpoint per arm
#   (set cm_endpoint_for_combined below) because PFS and OS come from the same
#   patients and would otherwise be double-counted. The other CheckMate endpoint
#   is still shown in the heatmaps.
# - Endpoints differ (TCGA = OS, JAVELIN = PFS only). Agreement in DIRECTION is
#   the main evidence; effect sizes are not directly comparable.
# - These are associations (prognostic), not causal effects. In the randomized
#   trials, the arm x feature interaction (section 05) is the quantity with a
#   causal interpretation (effect modification of a randomized treatment).
###############################################################################

options(stringsAsFactors = FALSE)

# ------------------------------- Working dir --------------------------------
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
  if (nzchar(p)) setwd(dirname(p))
}
# setwd("c:/Users/qt49/Downloads/R_claude/crosscohort")

# --------------------------------- Settings ---------------------------------
root   <- ".."                       # project root (folder holding tcga/, javelin/, checkmate/)
outdir <- "results_crosscohort"
cm_endpoint_for_combined <- "PFS"    # "PFS" or "OS": CheckMate endpoint used in the combined z
top_n_genes <- 40                    # genes shown in the consistent-gene heatmap

# --------------------------------- Packages ---------------------------------
if (is.null(getOption("repos")) || getOption("repos")["CRAN"] == "@CRAN@")
  options(repos = c(CRAN = "https://cloud.r-project.org"))
for (p in c("ggplot2", "pheatmap", "ggrepel")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
suppressPackageStartupMessages({ library(ggplot2); library(pheatmap); library(ggrepel) })

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
msg <- function(...) message(format(Sys.time(), "%H:%M:%S"), "  ", ...)

# --------------------------------- Inputs -----------------------------------
f <- function(...) file.path(root, ...)
files <- list(
  # pathway (Hallmark GSVA) Cox
  p_TCGA_OS     = f("tcga/results_tcga/06_survival/OS_Hallmark_score_Cox.csv"),
  p_JAV_Sun_PFS = f("javelin/results_javelin/07_PFS_pathways/Hallmark_GSVA_Cox_PFS_Sunitinib_arm.csv"),
  p_JAV_AA_PFS  = f("javelin/results_javelin/07_PFS_pathways/Hallmark_GSVA_Cox_PFS_Avelumab_Axitinib_arm.csv"),
  p_CM_Eve_PFS  = f("checkmate/results_checkmate/07_survival_pathways/PFS/PFS_Cox_pathway_Everolimus.csv"),
  p_CM_Niv_PFS  = f("checkmate/results_checkmate/07_survival_pathways/PFS/PFS_Cox_pathway_Nivolumab.csv"),
  p_CM_Eve_OS   = f("checkmate/results_checkmate/07_survival_pathways/OS/OS_Cox_pathway_Everolimus.csv"),
  p_CM_Niv_OS   = f("checkmate/results_checkmate/07_survival_pathways/OS/OS_Cox_pathway_Nivolumab.csv"),
  # gene Cox
  g_TCGA_OS     = f("tcga/results_tcga/06_survival/OS_gene_Cox_adjusted_and_unadjusted_all.csv"),
  g_JAV_Sun_PFS = f("javelin/results_javelin/06_PFS_genes/genes_Cox_PFS_Sunitinib_arm.csv"),
  g_JAV_AA_PFS  = f("javelin/results_javelin/06_PFS_genes/genes_Cox_PFS_Avelumab_Axitinib_arm.csv"),
  g_CM_Eve_PFS  = f("checkmate/results_checkmate/06_survival_genes/PFS/PFS_Cox_gene_Everolimus.csv"),
  g_CM_Niv_PFS  = f("checkmate/results_checkmate/06_survival_genes/PFS/PFS_Cox_gene_Nivolumab.csv"),
  g_CM_Eve_OS   = f("checkmate/results_checkmate/06_survival_genes/OS/OS_Cox_gene_Everolimus.csv"),
  g_CM_Niv_OS   = f("checkmate/results_checkmate/06_survival_genes/OS/OS_Cox_gene_Nivolumab.csv"),
  # arm x feature interaction (positive z = feature is worse on the non-IO arm
  # [Sunitinib / Everolimus] relative to the IO-containing arm)
  i_JAV_PFS_path = f("javelin/results_javelin/07_PFS_pathways/Hallmark_GSVA_Cox_PFS_interaction.csv"),
  i_CM_PFS_path  = f("checkmate/results_checkmate/07_survival_pathways/PFS/PFS_Cox_pathway_x_arm_interaction.csv"),
  i_CM_OS_path   = f("checkmate/results_checkmate/07_survival_pathways/OS/OS_Cox_pathway_x_arm_interaction.csv"),
  i_JAV_PFS_gene = f("javelin/results_javelin/06_PFS_genes/genes_Cox_PFS_interaction.csv"),
  i_CM_PFS_gene  = f("checkmate/results_checkmate/06_survival_genes/PFS/PFS_Cox_gene_x_arm_interaction.csv")
)
missing <- names(files)[!file.exists(unlist(files))]
if (length(missing)) stop("Missing input tables (run the per-cohort scripts first):\n  ",
                          paste(unlist(files[missing]), collapse = "\n  "))

rd <- function(x) read.csv(x, check.names = FALSE)
strip_hm <- function(x) sub("^HALLMARK_", "", x)

# Read one Cox table into a standard frame: feature, z, p, FDR, events
std <- function(path) {
  d <- rd(path)
  feat <- intersect(c("feature", "gene", "pathway"), names(d))[1]
  zcol <- intersect(c("wald_z", "z"), names(d))[1]
  pcol <- intersect(c("p_value", "p"), names(d))[1]
  ev   <- if ("events" %in% names(d)) d$events[1] else NA
  data.frame(feature = strip_hm(d[[feat]]), z = d[[zcol]], p = d[[pcol]],
             FDR = d[["FDR"]], events = ev)
}

# Description of each analysis (order = column order in all plots)
analyses <- data.frame(
  id       = c("TCGA_OS", "JAV_Sun_PFS", "JAV_AA_PFS", "CM_Eve_PFS", "CM_Niv_PFS", "CM_Eve_OS", "CM_Niv_OS"),
  label    = c("TCGA OS", "JAVELIN Sunitinib PFS", "JAVELIN Ave+Axi PFS",
               "CheckMate Everolimus PFS", "CheckMate Nivolumab PFS",
               "CheckMate Everolimus OS", "CheckMate Nivolumab OS"),
  cohort   = c("TCGA", "JAVELIN", "JAVELIN", "CheckMate", "CheckMate", "CheckMate", "CheckMate"),
  therapy  = c("Surgery (no trial drug)", "VEGFR-TKI", "IO + VEGFR-TKI", "mTOR inhibitor", "IO", "mTOR inhibitor", "IO"),
  endpoint = c("OS", "PFS", "PFS", "PFS", "PFS", "OS", "OS"),
  group    = c("TCGA", "JAV_Sun", "JAV_AA", "CM_Eve", "CM_Niv", "CM_Eve", "CM_Niv")
)
analyses$in_combined <- analyses$cohort != "CheckMate" | analyses$endpoint == cm_endpoint_for_combined

ann_col <- data.frame(Cohort = analyses$cohort, Therapy = analyses$therapy,
                      Endpoint = analyses$endpoint,
                      `In combined z` = ifelse(analyses$in_combined, "yes", "no"),
                      check.names = FALSE, row.names = analyses$label)
ann_colors <- list(
  Cohort   = c(TCGA = "#7f7f7f", JAVELIN = "#1b9e77", CheckMate = "#d95f02"),
  Therapy  = c(`Surgery (no trial drug)` = "#bdbdbd", `VEGFR-TKI` = "#e6ab02",
               `IO + VEGFR-TKI` = "#66a61e", `mTOR inhibitor` = "#a6761d", IO = "#7570b3"),
  Endpoint = c(OS = "#252525", PFS = "#d9d9d9"),
  `In combined z` = c(yes = "#000000", no = "#ffffff"))

z_palette <- colorRampPalette(c("#2166ac", "#67a9cf", "#f7f7f7", "#ef8a62", "#b2182b"))(101)
z_breaks  <- function(lim) seq(-lim, lim, length.out = 102)

# Matrix of z (features x analyses) for a prefix ("p" or "g")
build <- function(prefix) {
  tabs <- lapply(analyses$id, function(a) std(files[[paste0(prefix, "_", a)]]))
  names(tabs) <- analyses$id
  common <- Reduce(intersect, lapply(tabs, `[[`, "feature"))
  Z   <- sapply(tabs, function(t) t$z[match(common, t$feature)])
  FDR <- sapply(tabs, function(t) t$FDR[match(common, t$feature)])
  rownames(Z) <- rownames(FDR) <- common
  events <- sapply(tabs, function(t) t$events[1])
  list(Z = Z, FDR = FDR, events = events)
}

combine <- function(Z, events) {
  use <- analyses$id[analyses$in_combined]
  w <- sqrt(events[use]); if (any(is.na(w))) w[] <- 1
  zc <- as.vector(Z[, use, drop = FALSE] %*% w) / sqrt(sum(w^2))
  same <- apply(Z[, use, drop = FALSE], 1, function(r) all(r > 0) || all(r < 0))
  nsig <- rowSums(abs(Z[, use, drop = FALSE]) > 1.96 & sign(Z[, use, drop = FALSE]) == sign(zc))
  data.frame(combined_z = zc, combined_p = 2 * pnorm(-abs(zc)),
             same_direction_all_groups = same, n_groups_p05_same_direction = nsig,
             row.names = rownames(Z))
}

stars <- function(Z, FDR) {
  s <- matrix("", nrow(Z), ncol(Z), dimnames = dimnames(Z))
  s[abs(Z) > 1.96] <- "*"
  s[!is.na(FDR) & FDR < 0.05] <- "**"
  s
}

save_pheatmap <- function(ph, file, width, height) {
  png(file, width = width, height = height, units = "in", res = 300, bg = "white")
  grid::grid.newpage(); grid::grid.draw(ph$gtable); dev.off()
}

# ============================================================================
# 01  Hallmark pathways
# ============================================================================
msg("01 Hallmark pathways")
P <- build("p")
pc <- combine(P$Z, P$events)
ord <- order(pc$combined_z, decreasing = TRUE)
Zp <- P$Z[ord, ]; Fp <- P$FDR[ord, ]; pc <- pc[ord, ]

path_tab <- data.frame(pathway = rownames(Zp), round(Zp, 2), pc, check.names = FALSE)
path_tab$combined_FDR <- p.adjust(path_tab$combined_p, "BH")
colnames(path_tab)[2:8] <- paste0("z_", analyses$id)
write.csv(path_tab, file.path(outdir, "01_Hallmark_crosscohort_Cox_z.csv"), row.names = FALSE)

lim <- max(3, ceiling(quantile(abs(Zp), 0.98)))
Zplot <- pmax(pmin(Zp, lim), -lim); colnames(Zplot) <- analyses$label
S <- stars(Zp, Fp); colnames(S) <- analyses$label
row_ann <- data.frame(`Combined z` = pc$combined_z, check.names = FALSE, row.names = rownames(Zp))
ph <- pheatmap(Zplot, cluster_rows = FALSE, cluster_cols = FALSE,
               color = z_palette, breaks = z_breaks(lim),
               display_numbers = S, number_color = "black", fontsize_number = 9,
               annotation_col = ann_col, annotation_row = row_ann,
               annotation_colors = c(ann_colors, list(`Combined z` = z_palette)),
               gaps_col = c(1, 3), angle_col = 45, fontsize_row = 8, silent = TRUE,
               main = paste0("Hallmark scores vs outcome across cohorts (Cox z per 1 SD)\n",
                             "red = higher -> worse | * p<0.05, ** FDR<0.05\n",
                             "rows ordered by combined z (CheckMate ", cm_endpoint_for_combined, ")"))
save_pheatmap(ph, file.path(outdir, "01_Hallmark_crosscohort_heatmap.png"), 12, 13.5)

# Compact version: pathways significant in the combined z (FDR<0.05)
keep <- path_tab$pathway[path_tab$combined_FDR < 0.05]
if (length(keep) >= 2) {
  ph2 <- pheatmap(Zplot[keep, , drop = FALSE], cluster_rows = FALSE, cluster_cols = FALSE,
                  color = z_palette, breaks = z_breaks(lim),
                  display_numbers = S[keep, , drop = FALSE], number_color = "black",
                  annotation_col = ann_col, annotation_colors = ann_colors,
                  gaps_col = c(1, 3), angle_col = 45, silent = TRUE,
                  main = paste0("Hallmarks with combined FDR < 0.05 (", length(keep), " of ",
                                nrow(Zplot), ")\nred = higher -> worse outcome"))
  save_pheatmap(ph2, file.path(outdir, "01_Hallmark_crosscohort_heatmap_combinedFDR05.png"),
                10, 2.5 + 0.28 * length(keep))
}

# ============================================================================
# 02  Genes: consistency across cohorts
# ============================================================================
msg("02 Genes")
G <- build("g")
gc <- combine(G$Z, G$events)
gene_tab <- data.frame(gene = rownames(G$Z), round(G$Z, 2), gc, check.names = FALSE)
colnames(gene_tab)[2:8] <- paste0("z_", analyses$id)
gene_tab$combined_FDR <- p.adjust(gene_tab$combined_p, "BH")
gene_tab <- gene_tab[order(gene_tab$combined_p), ]
write.csv(gene_tab, file.path(outdir, "02_genes_crosscohort_Cox_z_all.csv"), row.names = FALSE)

n_groups <- sum(analyses$in_combined)
consistent <- gene_tab[gene_tab$same_direction_all_groups, ]
write.csv(consistent, file.path(outdir, "02_genes_same_direction_in_all_groups.csv"), row.names = FALSE)

gene_summary <- data.frame(
  metric = c("genes present in all analyses",
             paste0("genes with the same direction in all ", n_groups, " independent groups"),
             "expected by chance (2 / 2^groups x genes)",
             "genes with combined FDR < 0.05",
             "genes with combined FDR < 0.05 AND same direction in all groups"),
  value = c(nrow(gene_tab), nrow(consistent),
            round(nrow(gene_tab) * 2 / 2^n_groups),
            sum(gene_tab$combined_FDR < 0.05),
            sum(gene_tab$combined_FDR < 0.05 & gene_tab$same_direction_all_groups)))
write.csv(gene_summary, file.path(outdir, "02_genes_consistency_summary.csv"), row.names = FALSE)
print(gene_summary)

# Heatmap of top consistent genes (half worse, half better)
up <- head(consistent[consistent$combined_z > 0, ], top_n_genes / 2)
dn <- head(consistent[consistent$combined_z < 0, ], top_n_genes / 2)
top_genes <- c(up$gene, dn$gene)
if (length(top_genes) >= 2) {
  Zg <- G$Z[top_genes, , drop = FALSE]; Fg <- G$FDR[top_genes, , drop = FALSE]
  limg <- max(3, ceiling(quantile(abs(Zg), 0.98)))
  Zgp <- pmax(pmin(Zg, limg), -limg); colnames(Zgp) <- analyses$label
  Sg <- stars(Zg, Fg); colnames(Sg) <- analyses$label
  ph3 <- pheatmap(Zgp, cluster_rows = FALSE, cluster_cols = FALSE,
                  color = z_palette, breaks = z_breaks(limg),
                  display_numbers = Sg, number_color = "black", fontsize_number = 8,
                  annotation_col = ann_col, annotation_colors = ann_colors,
                  gaps_col = c(1, 3), gaps_row = nrow(up), angle_col = 45,
                  fontsize_row = 8, silent = TRUE,
                  main = paste0("Genes with the same survival direction in all ", n_groups,
                                " independent groups (top ", length(top_genes), " by combined z)\n",
                                "top block: higher -> worse | bottom block: higher -> better | * p<0.05, ** FDR<0.05"))
  save_pheatmap(ph3, file.path(outdir, "02_genes_consistent_top_heatmap.png"), 11, 3 + 0.22 * length(top_genes))
}

# ============================================================================
# 03  Replication of TCGA OS genes (FDR < 0.05) in each trial analysis
# ============================================================================
msg("03 TCGA replication")
tc <- std(files$g_TCGA_OS)
disc <- intersect(tc$feature[tc$FDR < 0.05], rownames(G$Z))
rep_tab <- do.call(rbind, lapply(analyses$id[-1], function(a) {
  same <- sign(G$Z[disc, a]) == sign(G$Z[disc, "TCGA_OS"])
  data.frame(analysis = analyses$label[analyses$id == a],
             tcga_genes = length(disc),
             same_direction_pct = 100 * mean(same),
             replicated_p05_n = sum(same & abs(G$Z[disc, a]) > 1.96),
             replicated_p05_pct = 100 * mean(same & abs(G$Z[disc, a]) > 1.96))
}))
write.csv(rep_tab, file.path(outdir, "03_TCGA_OS_genes_replication_in_trials.csv"), row.names = FALSE)
print(rep_tab)

rep_long <- rbind(
  data.frame(analysis = rep_tab$analysis, pct = rep_tab$same_direction_pct, what = "Same direction (any p)"),
  data.frame(analysis = rep_tab$analysis, pct = rep_tab$replicated_p05_pct, what = "Same direction and p < 0.05"))
rep_long$analysis <- factor(rep_long$analysis, levels = rev(rep_tab$analysis))
p_rep <- ggplot(rep_long, aes(pct, analysis, fill = what)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_vline(xintercept = 50, linetype = 2, colour = "grey40") +
  geom_text(aes(label = sprintf("%.0f%%", pct)), position = position_dodge(width = 0.8),
            hjust = -0.15, size = 3) +
  scale_fill_manual(values = c("Same direction (any p)" = "#9ecae1", "Same direction and p < 0.05" = "#08519c")) +
  scale_x_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.05))) +
  labs(title = paste0("Do TCGA OS genes (adjusted FDR < 0.05, n = ", length(disc), ") replicate in the trials?"),
       subtitle = "Dashed line = 50% (no agreement in direction). p < 0.05 by chance alone would be ~2.5% in the same direction.",
       x = "% of TCGA OS genes", y = NULL, fill = NULL) +
  theme_bw() + theme(legend.position = "bottom")
ggsave(file.path(outdir, "03_TCGA_OS_genes_replication_barplot.png"), p_rep, width = 9, height = 5, dpi = 300, bg = "white")

# ============================================================================
# 04  Correlation between analyses (do the same features rank the same way?)
# ============================================================================
msg("04 Correlations")
cor_plot <- function(Z, title, file) {
  C <- cor(Z, method = "spearman", use = "pairwise.complete.obs")
  dimnames(C) <- list(analyses$label, analyses$label)
  write.csv(round(C, 3), sub("\\.png$", ".csv", file))
  ph <- pheatmap(C, cluster_rows = FALSE, cluster_cols = FALSE,
                 color = z_palette, breaks = seq(-1, 1, length.out = 102),
                 display_numbers = matrix(sprintf("%.2f", C), nrow(C)), number_color = "black",
                 annotation_col = ann_col[, c("Cohort", "Therapy", "Endpoint")],
                 annotation_colors = ann_colors[c("Cohort", "Therapy", "Endpoint")],
                 gaps_col = c(1, 3), gaps_row = c(1, 3), angle_col = 45, silent = TRUE, main = title)
  save_pheatmap(ph, file, 10, 8)
}
cor_plot(P$Z, "Spearman correlation of Hallmark Cox z between analyses",
         file.path(outdir, "04_correlation_Hallmark_Cox_z.png"))
cor_plot(G$Z, paste0("Spearman correlation of gene Cox z between analyses (", nrow(G$Z), " genes)"),
         file.path(outdir, "04_correlation_gene_Cox_z.png"))

# ============================================================================
# 05  Treatment-specific (predictive) signal: interaction, JAVELIN vs CheckMate
# ============================================================================
# Both interactions are oriented the same way: z > 0 means a higher score is
# relatively WORSE on the non-IO arm (Sunitinib / Everolimus) than on the
# IO-containing arm (Avelumab+Axitinib / Nivolumab), i.e. high-score patients
# gain relatively more from the IO-containing arm.
msg("05 Interactions")
ri <- function(path) { d <- rd(path)
  data.frame(feature = strip_hm(d$feature), z = d$z_interaction, p = d$p_interaction, FDR = d$FDR_interaction) }
jp <- ri(files$i_JAV_PFS_path); cp <- ri(files$i_CM_PFS_path); co <- ri(files$i_CM_OS_path)
k <- Reduce(intersect, list(jp$feature, cp$feature, co$feature))
int_tab <- data.frame(pathway = k,
                      z_JAV_PFS = jp$z[match(k, jp$feature)], FDR_JAV_PFS = jp$FDR[match(k, jp$feature)],
                      z_CM_PFS  = cp$z[match(k, cp$feature)], FDR_CM_PFS  = cp$FDR[match(k, cp$feature)],
                      z_CM_OS   = co$z[match(k, co$feature)], FDR_CM_OS   = co$FDR[match(k, co$feature)])
int_tab$combined_z_PFS <- (int_tab$z_JAV_PFS + int_tab$z_CM_PFS) / sqrt(2)
int_tab$combined_p_PFS <- 2 * pnorm(-abs(int_tab$combined_z_PFS))
int_tab$combined_FDR_PFS <- p.adjust(int_tab$combined_p_PFS, "BH")
int_tab$same_direction_PFS <- sign(int_tab$z_JAV_PFS) == sign(int_tab$z_CM_PFS)
int_tab <- int_tab[order(-abs(int_tab$combined_z_PFS)), ]
write.csv(int_tab, file.path(outdir, "05_Hallmark_interaction_JAVELIN_vs_CheckMate.csv"), row.names = FALSE)

r_pfs <- cor(int_tab$z_JAV_PFS, int_tab$z_CM_PFS, method = "spearman")
r_os  <- cor(int_tab$z_JAV_PFS, int_tab$z_CM_OS,  method = "spearman")
lab <- head(int_tab$pathway, 12)
p_int <- ggplot(int_tab, aes(z_JAV_PFS, z_CM_PFS)) +
  annotate("rect", xmin = 1.96, xmax = Inf, ymin = 1.96, ymax = Inf, fill = "#7570b3", alpha = 0.08) +
  annotate("rect", xmin = -Inf, xmax = -1.96, ymin = -Inf, ymax = -1.96, fill = "#e6ab02", alpha = 0.10) +
  geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") +
  geom_hline(yintercept = c(-1.96, 1.96), linetype = 3, colour = "grey50") +
  geom_vline(xintercept = c(-1.96, 1.96), linetype = 3, colour = "grey50") +
  geom_point(aes(colour = combined_z_PFS), size = 2.5) +
  ggrepel::geom_text_repel(data = int_tab[int_tab$pathway %in% lab, ], aes(label = pathway),
                           size = 2.8, max.overlaps = 30) +
  scale_colour_gradient2(low = "#e6ab02", mid = "grey70", high = "#7570b3", midpoint = 0,
                         name = "Combined z") +
  labs(title = "Treatment-specific (predictive) Hallmark signal: JAVELIN vs CheckMate (PFS)",
       subtitle = paste0("Interaction z > 0: higher score -> relatively better on the IO-containing arm ",
                         "(Ave+Axi / Nivolumab) than on Sunitinib / Everolimus\n",
                         "Spearman r (JAVELIN PFS vs CheckMate PFS) = ", sprintf("%.2f", r_pfs),
                         " | vs CheckMate OS = ", sprintf("%.2f", r_os), " | dotted lines: |z| = 1.96"),
       x = "JAVELIN interaction z (Sunitinib vs Avelumab+Axitinib)",
       y = "CheckMate interaction z (Everolimus vs Nivolumab)") +
  theme_bw()
ggsave(file.path(outdir, "05_Hallmark_interaction_scatter_PFS.png"), p_int, width = 10, height = 8, dpi = 300, bg = "white")

Zi <- as.matrix(int_tab[, c("z_JAV_PFS", "z_CM_PFS", "z_CM_OS")]); rownames(Zi) <- int_tab$pathway
Zi <- Zi[order(int_tab$combined_z_PFS, decreasing = TRUE), ]
Fi <- as.matrix(int_tab[match(rownames(Zi), int_tab$pathway), c("FDR_JAV_PFS", "FDR_CM_PFS", "FDR_CM_OS")])
colnames(Zi) <- c("JAVELIN PFS\n(Sun vs Ave+Axi)", "CheckMate PFS\n(Eve vs Nivo)", "CheckMate OS\n(Eve vs Nivo)")
limi <- max(3, ceiling(max(abs(Zi))))
ph4 <- pheatmap(pmax(pmin(Zi, limi), -limi), cluster_rows = FALSE, cluster_cols = FALSE,
                color = colorRampPalette(c("#b35806", "#f1a340", "#f7f7f7", "#998ec3", "#542788"))(101),
                breaks = z_breaks(limi), display_numbers = stars(Zi, Fi), number_color = "black",
                angle_col = 0, fontsize_row = 8, silent = TRUE,
                main = paste0("Arm x Hallmark interaction z (purple = relatively better on IO-containing arm)\n",
                              "rows ordered by combined JAVELIN + CheckMate PFS z | * p<0.05, ** FDR<0.05"))
save_pheatmap(ph4, file.path(outdir, "05_Hallmark_interaction_heatmap.png"), 8, 13)

# Gene-level interaction agreement (expected to be weak)
jg <- ri(files$i_JAV_PFS_gene); cg <- ri(files$i_CM_PFS_gene)
gk <- intersect(jg$feature, cg$feature)
a <- jg$z[match(gk, jg$feature)]; b <- cg$z[match(gk, cg$feature)]
jtop <- intersect(jg$feature[jg$FDR < 0.05], gk)
gene_int_summary <- data.frame(
  metric = c("genes in both interaction tables",
             "Spearman r of gene interaction z (JAVELIN PFS vs CheckMate PFS)",
             "JAVELIN interaction genes FDR < 0.05",
             "... same direction in CheckMate (%)",
             "... same direction AND p < 0.05 in CheckMate (n)"),
  value = c(length(gk), round(cor(a, b, method = "spearman", use = "complete.obs"), 3), length(jtop),
            round(100 * mean(sign(a[match(jtop, gk)]) == sign(b[match(jtop, gk)])), 1),
            sum(sign(a[match(jtop, gk)]) == sign(b[match(jtop, gk)]) & abs(b[match(jtop, gk)]) > 1.96)))
write.csv(gene_int_summary, file.path(outdir, "05_gene_interaction_agreement_summary.csv"), row.names = FALSE)
print(gene_int_summary)

# ============================================================================
# Summary
# ============================================================================
summary_lines <- c(
  "CROSS-COHORT SUMMARY",
  paste0("Combined z uses 5 independent groups; CheckMate endpoint = ", cm_endpoint_for_combined),
  "",
  "Hallmarks with combined FDR < 0.05 (positive z = higher score -> worse outcome):",
  capture.output(print(path_tab[path_tab$combined_FDR < 0.05,
                                c("pathway", "combined_z", "combined_FDR", "same_direction_all_groups",
                                  "n_groups_p05_same_direction")], row.names = FALSE, digits = 3)),
  "",
  capture.output(print(gene_summary, row.names = FALSE)),
  "",
  "Top predictive Hallmarks (interaction, combined JAVELIN + CheckMate PFS):",
  capture.output(print(head(int_tab[, c("pathway", "z_JAV_PFS", "z_CM_PFS", "z_CM_OS",
                                        "combined_z_PFS", "combined_FDR_PFS")], 10), row.names = FALSE, digits = 3)),
  paste0("Spearman r interaction z JAVELIN PFS vs CheckMate PFS = ", round(r_pfs, 2),
         "; vs CheckMate OS = ", round(r_os, 2)))
writeLines(summary_lines, file.path(outdir, "00_SUMMARY.txt"))
cat(summary_lines, sep = "\n")

writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
msg("Done. Results in: ", normalizePath(outdir))
