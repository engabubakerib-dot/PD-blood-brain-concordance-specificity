# =============================================================================
# 06_publication_figures.R
# Project : Parkinson's disease blood-signature specificity vs substantia nigra
# Step 06 : five publication figures (300 dpi TIFF for submission + PNG preview)
#           and the unified summary tables, built only from results/ files.
#   Fig 1  Study design and cohort flow
#   Fig 2  Blood-brain concordance (scatter, RRHO2, direction agreement, Braak)
#   Fig 3  Protein translation (STRING network, plasma detectability, candidates)
#   Fig 4  Disease specificity of the locked blood panel (AUC forest, ROC, null)
#   Fig 5  Blood-cell composition (NLR proxy, panel vs cells, cell adjustment)
#   Table 1 cohorts; Table 2 key results with their source files
#
# Needs   : outputs of Scripts 02-05 (and data/processed for GSE49036 in Fig 2D)
# Run     : Rscript 06_publication_figures.R
# Outputs : results/figures/
# =============================================================================
set.seed(2026)
options(stringsAsFactors = FALSE)
for (p in c("ggplot2", "patchwork", "igraph", "pROC", "ggrepel")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(igraph); library(pROC); library(ggrepel) })
OUT <- "results/figures"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
rd <- function(f) read.csv(file.path("results", f), check.names = FALSE)

theme_pub <- theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 9),
        legend.key.size = unit(3, "mm"), strip.background = element_rect(fill = "grey95"))
COL <- c(up = "#B2182B", down = "#2166AC", grey = "grey75", pd = "#B2182B", other = "#2166AC", mixed = "#7F7F7F")
save_fig <- function(p, name, w, h) {          # w, h in mm (CBM: 90 single, 190 double column)
  ggsave(file.path(OUT, paste0(name, ".tiff")), p, width = w, height = h, units = "mm", dpi = 300, compression = "lzw")
  ggsave(file.path(OUT, paste0(name, ".png")),  p, width = w, height = h, units = "mm", dpi = 300)
  message("  saved ", name)
}

## ---- Inputs -----------------------------------------------------------------
design <- rd("qc/design_summary_02.csv")
excl   <- rd("qc/exclusions_applied.csv")
gbs    <- rd("concordance/genes_blood_vs_SN.csv")
dirag  <- rd("concordance/direction_agreement.csv")
csum   <- rd("concordance/concordance_summary.csv")
rr     <- rd("concordance/rrho2_blood_vs_SN.csv")
spec   <- rd("concordance/specificity_correlations.csv")
braak  <- rd("braak/GSE49036_braak_trend.csv")
cand   <- rd("protein/candidates_annotated.csv")
edges  <- rd("protein/string_edges_medium.csv")
ppi    <- rd("protein/string_ppi_enrichment.csv")
auc    <- rd("ml/auc_table.csv")
nullp  <- rd("ml/random_panel_null.csv")
scores <- rd("ml/panel_scores_all_samples.csv")
LOCKED <- readLines("results/ml/locked_model.txt")[1]
panel  <- rd(paste0("ml/panel_", LOCKED, ".csv"))
celld  <- rd("deconv/cell_scores_by_diagnosis.csv")
aucc   <- rd("deconv/auc_panel_vs_cells.csv")
adj    <- rd("deconv/cell_adjustment_summary.csv")
mba    <- rd("deconv/meta_blood_cellAdjusted.csv")
mb     <- rd("meta/meta_blood.csv")
c75adj <- rd("deconv/concordant_genes_after_cell_adjustment.csv")

# SN evidence WITHOUT GSE49036 (fixed-effect, GSE20292 + GSE20141), so that the
# Braak-trend test in GSE49036 is independent of how genes were selected
sn2 <- lapply(c("GSE20292", "GSE20141"), function(g) rd(sprintf("deg/%s__PD_vs_CTRL.csv", g))[, c("gene", "g", "v")])
sn2 <- merge(sn2[[1]], sn2[[2]], by = "gene", all = TRUE, suffixes = c("1", "2"))
w1 <- 1 / sn2$v1; w2 <- 1 / sn2$v2; w1[is.na(w1)] <- 0; w2[is.na(w2)] <- 0
sn2$g_fe <- (w1 * ifelse(is.na(sn2$g1), 0, sn2$g1) + w2 * ifelse(is.na(sn2$g2), 0, sn2$g2)) / (w1 + w2)
sn2$p_fe <- 2 * pnorm(-abs(sn2$g_fe * sqrt(w1 + w2)))
gbs$overlap <- with(gbs, ifelse(p_blood < 0.05 & p_SN < 0.05,
                     ifelse(sign(g_blood) == sign(g_SN), "concordant", "discordant"), "other"))
n_conc <- sum(gbs$overlap == "concordant"); n_disc <- sum(gbs$overlap == "discordant")

## ---- Figure 1: study design -------------------------------------------------
message("Figure 1")
na <- setNames(design$n_arrays, design$gse)
box <- data.frame(
  x = c(1, 1, 1, 2.6, 2.6, 2.6, 4.2, 4.2, 4.2, 2.6),
  y = c(5, 3.6, 2.2, 5, 3.6, 2.2, 5, 3.6, 2.2, 0.8),
  lab = c(sprintf("Blood, PD vs control\nGSE99039 (n=%d)\nGSE6613 (n=%d)\nGSE72267 (n=%d, drug-naive)", na["GSE99039"], na["GSE6613"], na["GSE72267"]),
          sprintf("Substantia nigra\nGSE49036 (n=%d, Braak)\nGSE20292 (n=%d)\nGSE20141 (n=%d), GSE7621 (n=%d)",
                  na["GSE49036"], na["GSE20292"], na["GSE20141"], na["GSE7621"]),
          sprintf("Blood, non-PD disease\nHD, atypical PD (GSE99039)\nAD: GSE63061 (n=%d)\nAD: GSE63060 (n=%d)", na["GSE63061"], na["GSE63060"]),
          sprintf("QC: sex check, scale fix,\ncorrelation outliers\n%d arrays excluded", nrow(excl)),
          "limma per cohort\n(sex, batch, age)\nrandom-effects meta-analysis",
          sprintf("Blood-SN concordance\nSpearman, direction, RRHO2\n%d concordant genes", n_conc),
          sprintf("Protein layer\nUniProt, STRING, HPA plasma\n%d candidates", nrow(cand)),
          sprintf("Locked %s panel (%d genes)\nGSE99039 train/val/test\nnested CV, null panels", LOCKED, nrow(panel) - 1),
          "Specificity: PD vs HD,\natypical PD, AD;\nexternal blood cohorts",
          "Blood-cell composition: marker scores, NLR proxy, cell-adjusted re-analysis, drug-naive and genetic-PD checks"),
  fill = c("in", "in", "in", "step", "step", "step", "step", "step", "step", "step"))
box$w <- ifelse(seq_len(nrow(box)) == 10, 3.9, 1.35); box$h <- ifelse(seq_len(nrow(box)) == 10, 0.55, 1.05)
arr <- data.frame(x = c(1.7, 1.7, 1.7, 2.6, 2.6, 3.3, 3.3, 4.2, 2.6), y = c(5, 3.6, 2.2, 4.45, 3.05, 2.2, 3.6, 4.45, 1.65),
                  xend = c(1.9, 1.9, 1.9, 2.6, 2.6, 3.5, 3.5, 4.2, 2.6), yend = c(5, 3.6, 2.2, 4.15, 2.75, 2.2, 3.6, 4.15, 1.1))
f1 <- ggplot() +
  geom_rect(data = box, aes(xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2, ymax = y + h / 2, fill = fill),
            colour = "grey30", linewidth = 0.3) +
  geom_text(data = box, aes(x, y, label = lab), size = 2.5, lineheight = 0.95) +
  geom_segment(data = arr, aes(x, y, xend = xend, yend = yend), arrow = arrow(length = unit(1.2, "mm")), linewidth = 0.3) +
  scale_fill_manual(values = c(`in` = "#FDDBC7", step = "#E0ECF4"), guide = "none") +
  coord_cartesian(xlim = c(0.25, 4.95), ylim = c(0.4, 5.6)) + theme_void()
save_fig(f1, "Figure1_study_design", 190, 120)

## ---- Figure 2: blood-brain concordance --------------------------------------
message("Figure 2")
r1 <- csum[csum$comparison == "blood_vs_SN", ]
f2a <- ggplot(gbs, aes(z_blood, z_SN)) +
  geom_hline(yintercept = 0, colour = "grey80") + geom_vline(xintercept = 0, colour = "grey80") +
  geom_point(data = subset(gbs, overlap == "other"), colour = "grey80", size = 0.25, alpha = 0.5) +
  geom_point(data = subset(gbs, overlap != "other"), aes(colour = overlap), size = 0.9) +
  scale_colour_manual(values = c(concordant = COL[["up"]], discordant = COL[["down"]])) +
  labs(title = "A  Blood vs SN meta-analysis", x = "Blood PD vs control (meta z)", y = "SN PD vs control (meta z)",
       colour = "p < 0.05 in both",
       subtitle = sprintf("Spearman rho = %.3f, p = %.1e, %d genes", r1$spearman_rho, r1$spearman_p, r1$n_genes)) +
  theme_pub + theme(legend.position = "bottom")
qlab <- c("up_blood / up_SN" = "up / up", "down_blood / down_SN" = "down / down",
          "up_blood / down_SN" = "up / down", "down_blood / up_SN" = "down / up")
rr$quadrant <- factor(qlab[rr$quadrant], levels = qlab[c(1, 3, 4, 2)])
f2b <- ggplot(rr, aes(i, j, fill = mlog10p)) + geom_raster() + facet_wrap(~ quadrant, ncol = 2) +
  scale_x_continuous(breaks = c(0, 0.5)) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
  scale_fill_viridis_c(name = "-log10 p") + coord_equal() +
  labs(title = "B  RRHO2 overlap (blood / SN)", x = "Blood rank (fraction of list)", y = "SN rank (fraction of list)") +
  theme_pub + theme(strip.text = element_text(size = 8), panel.spacing = unit(2, "mm"))
d2 <- subset(dirag, comparison == "blood_vs_SN" & n_genes > 1)
d2 <- rbind(d2[, c("gene_set", "n_genes", "pct_same", "binom_p")],
            data.frame(gene_set = "blood p<0.05 & SN p<0.05 (cell-adjusted blood)", n_genes = adj$bloodSN_both_p05_after_adjust,
                       pct_same = adj$bloodSN_pct_same, binom_p = adj$bloodSN_binom_p))
d2$label <- sprintf("%s (n = %d)", c("top 200 blood" , "p<0.05 both", "p<0.05 both, cell-adjusted")[match(d2$gene_set,
  c("top 200 blood genes", "blood p<0.05 & SN p<0.05", "blood p<0.05 & SN p<0.05 (cell-adjusted blood)"))], d2$n_genes)
f2c <- ggplot(d2, aes(pct_same, reorder(label, pct_same))) +
  geom_vline(xintercept = 50, linetype = 2, colour = "grey50") + geom_col(fill = "#F4A582", width = 0.6) +
  geom_text(aes(label = sprintf("%.1f%%\np = %.0e", pct_same, binom_p)), hjust = -0.1, size = 2.5, lineheight = 0.9) +
  scale_x_continuous(limits = c(0, 125), breaks = c(0, 25, 50, 75, 100)) +
  labs(title = "C  Direction agreement", x = "Same sign (%)", y = NULL) + theme_pub
bt <- merge(gbs[, c("gene", "g_blood", "p_blood")], braak[, c("gene", "t")], by = "gene")
bt <- merge(bt, sn2[, c("gene", "g_fe", "p_fe")], by = "gene")
bt$indep <- bt$p_blood < 0.05 & bt$p_fe < 0.05 & sign(bt$g_blood) == sign(bt$g_fe)
bt$signed_t <- bt$t * sign(bt$g_blood)
n_ind <- sum(bt$indep)
bt$set <- factor(ifelse(bt$indep, "concordant", "other"), levels = c("concordant", "other"))
wt <- wilcox.test(bt$signed_t[bt$indep], bt$signed_t[!bt$indep])
braak_indep <- data.frame(n_concordant_without_GSE49036 = n_ind,
                          median_signed_t_concordant = median(bt$signed_t[bt$indep]),
                          median_signed_t_other = median(bt$signed_t[!bt$indep]), wilcoxon_p = wt$p.value)
write.csv(braak_indep, file.path(OUT, "braak_independent_test.csv"), row.names = FALSE)
f2d <- ggplot(bt, aes(signed_t, fill = set)) + geom_density(alpha = 0.55, colour = NA) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  scale_fill_manual(values = c(concordant = COL[["up"]], other = "grey70"),
                    labels = c(concordant = sprintf("blood-SN concordant (n = %d)", n_ind), other = "all other genes")) +
  labs(title = "D  Braak trend, GSE49036 held out",
       subtitle = sprintf("Held-out selection; Wilcoxon p = %.2g", wt$p.value),
       x = "Braak-trend t, signed by blood direction", y = "Density", fill = NULL) +
  theme_pub + theme(legend.position = "bottom")
f2 <- (wrap_elements(full = f2a) | wrap_elements(full = f2b)) / (wrap_elements(full = f2c) | wrap_elements(full = f2d)) +
  plot_layout(heights = c(1, 0.95))
save_fig(f2, "Figure2_blood_brain_concordance", 190, 170)

## ---- Figure 3: protein layer ------------------------------------------------
message("Figure 3")
e <- unique(edges[, c("preferredName_A", "preferredName_B", "score")])
gr <- simplify(graph_from_data_frame(e, directed = FALSE), edge.attr.comb = "max")
set.seed(2026); lay <- layout_with_fr(gr)
nd <- data.frame(gene = V(gr)$name, x = lay[, 1], y = lay[, 2], degree = degree(gr))
nd <- merge(nd, cand[, c("gene", "concordant", "g_blood", "measurable_in_plasma", "is_hub")], by = "gene", all.x = TRUE)
nd$direction <- ifelse(nd$g_blood > 0, "up in PD blood", "down in PD blood")
el <- as_edgelist(gr); ed <- data.frame(x = lay[match(el[, 1], V(gr)$name), 1], y = lay[match(el[, 1], V(gr)$name), 2],
                                       xend = lay[match(el[, 2], V(gr)$name), 1], yend = lay[match(el[, 2], V(gr)$name), 2])
pa <- ppi[ppi$set == "all" & ppi$confidence == "medium", ]
f3a <- ggplot() + geom_segment(data = ed, aes(x, y, xend = xend, yend = yend), colour = "grey80", linewidth = 0.2) +
  geom_point(data = nd, aes(x, y, size = degree, fill = direction, shape = concordant %in% TRUE), colour = "black", stroke = 0.2) +
  geom_text_repel(data = subset(nd, degree >= 7 | gene %in% c("HSPA6", "PILRA", "FH", "PTGDS", "SYK", "ADAM17", "HLA-E", "TRIM25")),
                  aes(x, y, label = gene), size = 2.5, min.segment.length = 0, segment.size = 0.2, max.overlaps = 50, seed = 2026) +
  scale_fill_manual(values = c("up in PD blood" = COL[["up"]], "down in PD blood" = COL[["down"]]), na.value = "grey70", na.translate = FALSE) +
  scale_shape_manual(values = c(`TRUE` = 21, `FALSE` = 24), labels = c(`TRUE` = "blood-SN concordant", `FALSE` = "other candidate")) +
  scale_size(range = c(0.8, 4)) +
  labs(title = "A  STRING network (combined score >= 0.4)",
       subtitle = sprintf("%d edges vs %d expected, PPI enrichment p = %.4f", pa$number_of_edges, pa$expected_number_of_edges, pa$p_value),
       fill = NULL, shape = NULL, size = "Degree") +
  theme_void(base_size = 9) + theme(plot.title = element_text(face = "bold", size = 9), legend.position = "right") +
  guides(fill = guide_legend(override.aes = list(shape = 21, size = 3)))
sets <- list(concordant = cand$concordant %in% TRUE, discordant = cand$discordant %in% TRUE,
             `blood top 50` = cand$blood_top50 %in% TRUE, `SN top 50` = cand$SN_top50 %in% TRUE)
pdat <- do.call(rbind, lapply(names(sets), function(s) data.frame(set = s,
  status = c("immunoassay", "mass spectrometry only", "secreted to blood only", "not reported"),
  n = with(cand[sets[[s]], ], c(sum(plasma_detected_IM %in% TRUE),
                                sum(!(plasma_detected_IM %in% TRUE) & plasma_detected_MS %in% TRUE),
                                sum(!(plasma_detected_IM %in% TRUE) & !(plasma_detected_MS %in% TRUE) & secreted_to_blood %in% TRUE),
                                sum(!measurable_in_plasma %in% TRUE))))))
pdat$status <- factor(pdat$status, levels = rev(c("immunoassay", "mass spectrometry only", "secreted to blood only", "not reported")))
f3b <- ggplot(pdat, aes(n, set, fill = status)) + geom_col(width = 0.65) +
  scale_fill_manual(values = c(immunoassay = "#67001F", `mass spectrometry only` = "#D6604D",
                               `secreted to blood only` = "#FDDBC7", `not reported` = "grey85")) +
  labs(title = "B  Plasma detectability (HPA)", x = "Proteins", y = NULL, fill = NULL) +
  theme_pub + theme(legend.position = "bottom") + guides(fill = guide_legend(ncol = 2, reverse = TRUE))
top <- subset(cand, concordant & measurable_in_plasma)
top$adj_survives <- top$gene %in% c75adj$gene[c75adj$survives %in% TRUE]
top <- head(top[order(-top$priority_score, top$p_blood), ], 15)
f3c <- ggplot(top, aes(g_blood, g_SN, label = gene)) + geom_hline(yintercept = 0, colour = "grey80") +
  geom_vline(xintercept = 0, colour = "grey80") +
  geom_point(aes(shape = adj_survives, size = priority_score), colour = "#B2182B", fill = "#F4A582") +
  geom_text_repel(size = 2.5, min.segment.length = 0, segment.size = 0.2, max.overlaps = 50, seed = 2026) +
  scale_shape_manual(values = c(`TRUE` = 21, `FALSE` = 4),
                     labels = c(`TRUE` = "survives cell adjustment", `FALSE` = "lost after cell adjustment")) +
  scale_size(range = c(1.5, 3.5), guide = "none") +
  labs(title = "C  Concordant, plasma-measurable", x = "Blood effect (Hedges g)", y = "SN effect (Hedges g)",
       shape = NULL) + theme_pub + theme(legend.position = "bottom") + guides(shape = guide_legend(ncol = 1))
f3 <- wrap_elements(full = f3a) / (wrap_elements(full = f3b) | wrap_elements(full = f3c)) + plot_layout(heights = c(1.15, 1))
save_fig(f3, "Figure3_protein_translation", 190, 200)

## ---- Figure 4: disease specificity ------------------------------------------
message("Figure 4")
L <- subset(auc, locked %in% c(TRUE, "TRUE"))
L$label <- paste0(L$contrast, "  ", L$cohort, c("VALIDATION" = " (val)", "TEST (used once)" = " (test)",
                  "VALIDATION+TEST" = " (val+test)", external = "")[L$note])
L$type <- ifelse(L$contrast == "PD vs CTRL", "PD vs control",
          ifelse(grepl("^PD vs", L$contrast), "PD vs other disease", "other disease vs control"))
L$label <- factor(L$label, levels = L$label[order(L$type, L$AUC)])
f4a <- ggplot(L, aes(AUC, label, colour = type)) + geom_vline(xintercept = 0.5, linetype = 2, colour = "grey50") +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.25) + geom_point(size = 1.6) +
  scale_colour_manual(values = c("PD vs control" = COL[["pd"]], "other disease vs control" = COL[["other"]],
                                 "PD vs other disease" = COL[["mixed"]])) +
  coord_cartesian(xlim = c(0.25, 0.95)) +
  labs(title = sprintf("A  Locked %s panel (%d genes)", LOCKED, nrow(panel) - 1), x = "AUC (DeLong 95% CI)", y = NULL, colour = NULL) +
  theme_pub + theme(legend.position = "bottom")
curves <- list(c("GSE99039", "TEST", "PD", "PD vs CTRL, GSE99039 test"),
               c("GSE99039", "VALTEST", "HD", "HD vs CTRL, GSE99039"),
               c("GSE6613", "external", "PD", "PD vs CTRL, GSE6613"),
               c("GSE72267", "external", "PD", "PD vs CTRL, GSE72267"),
               c("GSE63061", "external", "AD", "AD vs CTRL, GSE63061"))
roc_df <- do.call(rbind, lapply(curves, function(cv) {
  s <- scores[scores$cohort == cv[1] & (if (cv[2] == "VALTEST") scores$set %in% c("VALIDATION", "TEST") else scores$set == cv[2]), ]
  s <- s[s$grp %in% c(cv[3], "CTRL"), ]
  if (sum(s$grp == "CTRL") < 3 || sum(s$grp == cv[3]) < 3) return(NULL)
  r <- roc(s$grp, s[[LOCKED]], levels = c("CTRL", cv[3]), direction = "<", quiet = TRUE)
  data.frame(curve = sprintf("%s (AUC %.2f)", cv[4], auc(r)), fpr = 1 - r$specificities, tpr = r$sensitivities)
}))
f4b <- ggplot(roc_df, aes(fpr, tpr, colour = curve)) + geom_abline(linetype = 2, colour = "grey60") +
  geom_step(linewidth = 0.5) + coord_equal() + scale_colour_brewer(palette = "Dark2") +
  labs(title = "B  ROC curves", x = "1 - specificity", y = "Sensitivity", colour = NULL) +
  theme_pub + theme(legend.position = "bottom") + guides(colour = guide_legend(ncol = 1))
nl <- data.frame(what = c("Locked panel (TEST)", "Random 10-gene panels: mean", "Random panels: 95th percentile"),
                 AUC = c(nullp$test_AUC, nullp$null_mean, nullp$null_95pct))
f4c <- ggplot(nl, aes(AUC, what)) + geom_vline(xintercept = 0.5, linetype = 2, colour = "grey50") +
  geom_point(size = 2, colour = c(COL[["pd"]], "grey40", "grey40")) +
  labs(title = "C  Panel vs random panels", subtitle = sprintf("Empirical p = %.3f", nullp$empirical_p),
       x = "TEST AUC (PD vs CTRL)", y = NULL) + scale_x_continuous(breaks = c(0.4, 0.6, 0.8)) +
  coord_cartesian(xlim = c(0.4, 0.8)) + theme_pub
f4 <- wrap_elements(full = f4a) / (wrap_elements(full = f4b) | wrap_elements(full = f4c)) + plot_layout(heights = c(1.15, 1))
save_fig(f4, "Figure4_disease_specificity", 190, 190)

## ---- Figure 5: blood-cell composition ---------------------------------------
message("Figure 5")
nl5 <- subset(celld, cell == "NLR_proxy")
nl5$label <- paste(nl5$contrast, nl5$cohort, sep = "  ")
nl5$disease <- sub(" vs.*", "", nl5$contrast)
nl5$se <- sqrt((nl5$n_case + nl5$n_control) / (nl5$n_case * nl5$n_control) + nl5$cohens_d^2 / (2 * (nl5$n_case + nl5$n_control)))
f5a <- ggplot(nl5, aes(cohens_d, reorder(label, cohens_d), colour = disease == "PD")) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_errorbarh(aes(xmin = cohens_d - 1.96 * se, xmax = cohens_d + 1.96 * se), height = 0.25) + geom_point(size = 1.6) +
  scale_colour_manual(values = c(`TRUE` = COL[["pd"]], `FALSE` = COL[["other"]]), labels = c(`TRUE` = "PD", `FALSE` = "other disease")) +
  labs(title = "A  Neutrophil-to-lymphocyte proxy", x = "Cohen's d vs controls (95% CI)", y = NULL, colour = NULL) +
  theme_pub + theme(legend.position = "bottom")
ac <- aucc; ac$label <- paste(ac$contrast, ac$cohort, sep = "  ")
ac$predictor <- factor(ac$predictor, levels = c("panel (as locked)", "blood-cell scores only", "panel + cell scores", "panel residualised on cells"))
f5b <- ggplot(ac, aes(AUC, label, colour = predictor)) + geom_vline(xintercept = 0.5, linetype = 2, colour = "grey50") +
  geom_point(position = position_dodge(width = 0.65), size = 1.2) +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), position = position_dodge(width = 0.65), height = 0.2, linewidth = 0.3) +
  scale_colour_manual(values = c("#B2182B", "#2166AC", "#7F7F7F", "#F4A582")) +
  labs(title = "B  Panel vs blood-cell composition", x = "AUC (DeLong 95% CI)", y = NULL, colour = NULL) +
  theme_pub + theme(legend.position = "bottom") + guides(colour = guide_legend(ncol = 2))
m1 <- merge(mb[, c("gene", "z")], mba[, c("gene", "z")], by = "gene", suffixes = c("_raw", "_adj"))
m1$concordant <- m1$gene %in% gbs$gene[gbs$overlap == "concordant"]
f5c <- ggplot(m1, aes(z_raw, z_adj)) + geom_abline(linetype = 2, colour = "grey60") +
  geom_point(data = subset(m1, !concordant), colour = "grey75", size = 0.25, alpha = 0.5) +
  geom_point(data = subset(m1, concordant), colour = COL[["up"]], size = 0.9) + coord_equal() +
  labs(title = "C  Cell-adjusted blood meta z",
       subtitle = sprintf("rho = %.2f; %d/%d concordant keep p<0.05", adj$spearman_raw_vs_adjusted_z,
                          adj$concordant75_survive_p05_same_dir, adj$concordant75_n),
       x = "Unadjusted", y = "Adjusted for cell scores") + theme_pub
f5 <- (wrap_elements(full = f5a) | wrap_elements(full = f5c)) / wrap_elements(full = f5b) + plot_layout(heights = c(0.9, 1.2))
save_fig(f5, "Figure5_blood_cell_composition", 190, 200)

## ---- Tables -----------------------------------------------------------------
message("Tables")
grp_counts <- function(gse, map) {
  f <- file.path("data/processed", paste0(gse, "_pheno.csv")); if (!file.exists(f)) return(NA)
  ph <- read.csv(f, check.names = FALSE); ph <- ph[!ph$sample_id %in% excl$sample_id[excl$gse == gse], ]
  tb <- table(unname(map[ph$group])); paste(names(tb), tb, sep = " ", collapse = "; ")
}
maps <- list(GSE99039 = c(IPD = "PD", CONTROL = "control", HD = "HD", HD_HD_BATCH = "HD", MSA = "atypical", PSP = "atypical",
                          CBD = "atypical", ATYPICAL_PD = "atypical", GPD = "genetic PD"),
             GSE6613 = c("Parkinson's disease" = "PD", "healthy control" = "control", "neurological disease control" = "neurological control"),
             GSE72267 = c("Parkinson's disease" = "PD (drug-naive)", Healthy = "control"),
             GSE49036 = c("Parkinson's disease" = "PD", control = "control", "incidental Lewy body disease" = "iLBD"),
             GSE20292 = c("Parkinsons disease" = "PD", Control = "control"),
             GSE20141 = c("Parkinson's disease" = "PD", control = "control"),
             GSE7621 = c("Parkinson's Disease" = "PD", "Old Control" = "control"),
             GSE63061 = c(AD = "AD", CTL = "control"), GSE63060 = c(AD = "AD", CTL = "control"))
plat <- c(GSE99039 = "GPL570", GSE6613 = "GPL96", GSE72267 = "GPL571", GSE49036 = "GPL570", GSE20292 = "GPL96",
          GSE20141 = "GPL570 (laser-captured neurons)", GSE7621 = "GPL570", GSE63061 = "GPL10558", GSE63060 = "GPL6947")
t1 <- data.frame(cohort = design$gse, tissue = design$tissue, platform = plat[design$gse],
                 arrays_analysed = design$n_arrays,
                 excluded = sapply(design$gse, function(g) sum(excl$gse == g)),
                 groups_after_QC = sapply(design$gse, function(g) grp_counts(g, maps[[g]])),
                 genes_tested = design$n_genes, covariates = design$covariates)
write.csv(t1, file.path(OUT, "Table1_cohorts.csv"), row.names = FALSE)

Lt <- subset(auc, locked %in% c(TRUE, "TRUE"))
gt <- function(co, ct, nt) { r <- Lt[Lt$cohort == co & Lt$contrast == ct & Lt$note == nt, ]
  if (!nrow(r)) NA else sprintf("%.3f (%.3f-%.3f)", r$AUC, r$CI_low, r$CI_high) }
dag <- dirag[dirag$comparison == "blood_vs_SN" & dirag$gene_set == "blood p<0.05 & SN p<0.05", ]
t2 <- data.frame(
  result = c("Blood PD vs control genes at FDR < 0.05 (meta-analysis)",
             "SN PD vs control genes at FDR < 0.05 (3 cohorts / 4 cohorts)",
             "Blood-SN Spearman rho (meta z)",
             "Genes p<0.05 in both blood and SN (expected by chance)",
             "Same direction among them",
             "Same direction after blood-cell adjustment",
             "Correlation of PD and AD blood signatures (GSE63061 / GSE63060)",
             "STRING PPI enrichment, all candidates (medium)",
             "Concordant genes measurable in plasma (HPA)",
             "Locked panel TEST AUC, PD vs control (95% CI)",
             "Random 10-gene panels, empirical p",
             "Panel AUC external: GSE6613 / GSE72267",
             "Panel AUC, AD vs control: GSE63061 / GSE63060",
             "Blood-cell scores only, TEST AUC",
             "NLR proxy Cohen's d: PD (GSE99039, GSE6613), HD, AD (GSE63061)",
             "Concordant genes surviving cell adjustment",
             "Braak trend, concordant genes chosen without GSE49036 (n; Wilcoxon p)"),
  value = c(sum(mb$fdr < 0.05, na.rm = TRUE),
            sprintf("%d / %d", sum(rd("meta/meta_SN.csv")$fdr < 0.05, na.rm = TRUE), sum(rd("meta/meta_SN_plus7621.csv")$fdr < 0.05, na.rm = TRUE)),
            sprintf("%.3f (p = %.1e)", r1$spearman_rho, r1$spearman_p),
            sprintf("%d (%.0f)", dag$n_genes, mean(gbs$p_blood < 0.05) * mean(gbs$p_SN < 0.05) * nrow(gbs)),
            sprintf("%d/%d = %.1f%% (binomial p = %.1e)", dag$same_direction, dag$n_genes, dag$pct_same, dag$binom_p),
            sprintf("%d/%d = %.1f%% (p = %.1e)", adj$bloodSN_same_direction, adj$bloodSN_both_p05_after_adjust, adj$bloodSN_pct_same, adj$bloodSN_binom_p),
            paste(sprintf("%.2f", spec$spearman_rho[grepl("GSE63061|GSE63060", spec$comparison)]), collapse = " / "),
            sprintf("%d vs %d edges, p = %.4f", pa$number_of_edges, pa$expected_number_of_edges, pa$p_value),
            sprintf("%d/%d", sum(cand$concordant & cand$measurable_in_plasma, na.rm = TRUE), sum(cand$concordant, na.rm = TRUE)),
            gt("GSE99039", "PD vs CTRL", "TEST (used once)"),
            sprintf("%.3f", nullp$empirical_p),
            paste(gt("GSE6613", "PD vs CTRL", "external"), gt("GSE72267", "PD vs CTRL", "external"), sep = " / "),
            paste(gt("GSE63061", "AD vs CTRL", "external"), gt("GSE63060", "AD vs CTRL", "external"), sep = " / "),
            with(subset(aucc, cohort == "GSE99039" & contrast == "PD vs CTRL" & predictor == "blood-cell scores only"),
                 sprintf("%.3f (%.3f-%.3f)", AUC, CI_low, CI_high)),
            paste(sprintf("%.2f", c(nl5$cohens_d[nl5$cohort == "GSE99039" & nl5$contrast == "PD vs CTRL"],
                                     nl5$cohens_d[nl5$cohort == "GSE6613" & nl5$contrast == "PD vs CTRL"],
                                     nl5$cohens_d[nl5$contrast == "HD vs CTRL"],
                                     nl5$cohens_d[nl5$cohort == "GSE63061"])), collapse = ", "),
            sprintf("%d/%d", adj$concordant75_survive_p05_same_dir, adj$concordant75_n),
            sprintf("%d; p = %.2g", braak_indep$n_concordant_without_GSE49036, braak_indep$wilcoxon_p)),
  source = c("results/meta/meta_blood.csv", "results/meta/meta_SN*.csv", "results/concordance/concordance_summary.csv",
             "results/concordance/direction_agreement.csv", "results/concordance/direction_agreement.csv",
             "results/deconv/cell_adjustment_summary.csv", "results/concordance/specificity_correlations.csv",
             "results/protein/string_ppi_enrichment.csv", "results/protein/candidates_annotated.csv",
             "results/ml/auc_table.csv", "results/ml/random_panel_null.csv", "results/ml/auc_table.csv",
             "results/ml/auc_table.csv", "results/deconv/auc_panel_vs_cells.csv",
             "results/deconv/cell_scores_by_diagnosis.csv", "results/deconv/cell_adjustment_summary.csv",
             "results/figures/braak_independent_test.csv"))
write.csv(t2, file.path(OUT, "Table2_key_results.csv"), row.names = FALSE)
print(t2, row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_06.txt"))
message("\nDone: results/figures/ (Figure1-5 .tiff + .png, Table1_cohorts.csv, Table2_key_results.csv)")
