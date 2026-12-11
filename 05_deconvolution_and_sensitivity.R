# =============================================================================
# 05_deconvolution_and_sensitivity.R
# Project : Parkinson's disease blood-signature specificity vs substantia nigra
# Step 05 : is the PD blood signal a blood-cell-composition shift?
#   (1) per-sample blood-cell scores: marker-gene scores (neutrophil,
#       lymphocyte, monocyte, erythroid/reticulocyte, platelet) + NLR proxy;
#       MCP-counter as a cross-check if installed; CIBERSORT LM22 optional
#   (2) cell scores by diagnosis in every blood cohort
#   (3) limma PD vs CTRL re-run adjusting for cell scores; adjusted blood
#       meta-analysis; how many genes and how much blood-SN agreement survive
#   (4) ML panel score vs cell scores: composition-only baseline, panel +
#       cells, and the cell-residualised panel score in every contrast
#   (5) drug-naive check (GSE72267) and genetic-PD sensitivity (GSE99039)
#
# Needs   : Scripts 02 and 04 outputs (results/meta, results/concordance, results/ml)
# Run     : Rscript 05_deconvolution_and_sensitivity.R
# RAM     : < 2 GB      Time: ~5-10 min (one meta-analysis)
# Outputs : results/deconv/
# =============================================================================

## ---- 0. Settings ------------------------------------------------------------
set.seed(2026)
options(stringsAsFactors = FALSE)
OUT <- "results/deconv"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
CIBERSORT_R  <- "tools/CIBERSORT.R"   # optional: place CIBERSORT.R and LM22.txt here
CIBERSORT_LM <- "tools/LM22.txt"      #           (free registration at cibersortx.stanford.edu)

for (p in c("metafor", "pROC", "ggplot2")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({ library(limma); library(metafor); library(pROC); library(ggplot2) })
source("R/00_utils.R")
HAS_MCP <- requireNamespace("MCPcounter", quietly = TRUE)
if (!HAS_MCP) {
  message("MCPcounter not installed - trying GitHub (ebecht/MCPcounter); marker scores are used either way")
  try({ if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
        remotes::install_github("ebecht/MCPcounter", ref = "master", subdir = "Source", upgrade = "never") }, silent = TRUE)
  HAS_MCP <- requireNamespace("MCPcounter", quietly = TRUE)
}
HAS_CIB <- file.exists(CIBERSORT_R) && file.exists(CIBERSORT_LM) && requireNamespace("immunedeconv", quietly = TRUE)

## ---- 1. Cell scores ---------------------------------------------------------
# Marker genes chosen for whole blood (cell type with clearly highest expression)
MARKERS <- list(
  neutrophil = c("FCGR3B", "CXCR2", "CXCR1", "CSF3R", "FPR2"),
  lymphocyte = c("CD3E", "CD3D", "CD2", "LCK", "CD247", "MS4A1", "CD79A", "CD19"),
  monocyte   = c("CD14", "FCN1", "CSF1R", "VCAN"),
  erythroid  = c("ALAS2", "CA1", "SLC4A1", "AHSP"),
  platelet   = c("PPBP", "PF4", "ITGA2B", "GP9"))
CELL_COVS <- c("neutrophil", "lymphocyte", "monocyte", "erythroid")

cell_scores <- function(x) {
  z <- t(scale(t(x)))
  out <- sapply(names(MARKERS), function(ct) {
    g <- intersect(MARKERS[[ct]], rownames(z))
    if (length(g) < 2) return(rep(NA_real_, ncol(z)))
    colMeans(z[g, , drop = FALSE], na.rm = TRUE)
  })
  out <- as.data.frame(out); out$NLR_proxy <- out$neutrophil - out$lymphocyte
  out$n_markers <- paste(sapply(MARKERS, function(m) sum(m %in% rownames(z))), collapse = "/")
  if (HAS_MCP) {
    mcp <- tryCatch(MCPcounter::MCPcounter.estimate(x, featuresType = "HUGO_symbols"), error = function(e) NULL)
    if (!is.null(mcp)) for (r in intersect(c("T cells", "B lineage", "Monocytic lineage", "Neutrophils", "NK cells"), rownames(mcp)))
      out[[paste0("MCP_", gsub(" ", "_", r))]] <- mcp[r, ]
  }
  if (HAS_CIB) {
    immunedeconv::set_cibersort_binary(CIBERSORT_R); immunedeconv::set_cibersort_mat(CIBERSORT_LM)
    cb <- tryCatch(immunedeconv::deconvolute(x, "cibersort"), error = function(e) NULL)
    if (!is.null(cb)) { m <- as.matrix(cb[, -1]); rownames(m) <- cb$cell_type
      for (r in rownames(m)) out[[paste0("CIB_", make.names(r))]] <- m[r, colnames(x)] }
  }
  out
}

BLOOD <- c("GSE99039", "GSE6613", "GSE72267", "GSE63061", "GSE63060", "GSE112676")
BLOOD <- BLOOD[vapply(BLOOD, has_cohort, logical(1))]
cells <- list(); dat <- list()
for (g in BLOOD) {
  d <- load_cohort(g)
  cs <- cell_scores(d$x)
  cells[[g]] <- data.frame(cohort = g, sample_id = d$ph$sample_id, grp = d$ph$grp,
                           set = if (g == "GSE99039") d$ph[["learning set:ch1"]] else "external", cs)
  if (g %in% c("GSE99039", "GSE6613", "GSE72267")) dat[[g]] <- list(x = d$x, ph = d$ph, cs = cs)
  message(sprintf("[%s] cell scores for %d arrays (markers found N/L/M/E/P: %s)%s", g, nrow(cs), cs$n_markers[1],
                  if (HAS_MCP) " + MCP-counter" else ""))
  rm(d); invisible(gc())
}
cell_tab <- do.call(rbind, lapply(cells, function(c) c[, !names(c) %in% "n_markers"]))
write.csv(cell_tab, file.path(OUT, "cell_scores_all_samples.csv"), row.names = FALSE)
if (HAS_MCP && "MCP_Neutrophils" %in% names(cell_tab))
  message(sprintf("  marker vs MCP-counter neutrophil score: Spearman rho = %.2f",
                  cor(cell_tab$neutrophil, cell_tab$MCP_Neutrophils, method = "spearman", use = "complete")))

## ---- 2. Cell scores by diagnosis --------------------------------------------
cmp <- list(c("PD", "CTRL"), c("HD", "CTRL"), c("ATYP", "CTRL"), c("GPD", "CTRL"), c("NDC", "CTRL"),
            c("AD", "CTRL"), c("ALS", "CTRL"))
diff_rows <- list()
for (g in names(cells)) for (cc in cmp) for (ct in c(names(MARKERS), "NLR_proxy")) {
  s <- cells[[g]]; a <- s[[ct]][s$grp == cc[1]]; b <- s[[ct]][s$grp == cc[2]]
  if (length(a) < 3 || length(b) < 3 || all(is.na(a))) next
  dval <- (mean(a, na.rm = TRUE) - mean(b, na.rm = TRUE)) / sqrt((var(a, na.rm = TRUE) + var(b, na.rm = TRUE)) / 2)
  diff_rows[[length(diff_rows) + 1]] <- data.frame(cohort = g, contrast = paste(cc[1], "vs", cc[2]), cell = ct,
    n_case = length(a), n_control = length(b), cohens_d = dval, wilcox_p = wilcox.test(a, b)$p.value)
}
cell_diff <- do.call(rbind, diff_rows)
cell_diff$fdr <- p.adjust(cell_diff$wilcox_p, "BH")
write.csv(cell_diff, file.path(OUT, "cell_scores_by_diagnosis.csv"), row.names = FALSE)
message("\nNLR proxy, disease vs control (Cohen's d):")
print(subset(cell_diff, cell == "NLR_proxy")[, c("cohort", "contrast", "n_case", "n_control", "cohens_d", "wilcox_p")], row.names = FALSE)

## ---- 3. Cell-adjusted limma and blood meta-analysis -------------------------
hedges <- function(t, n1, n2) { g <- (1 - 3 / (4 * (n1 + n2) - 9)) * t * sqrt(1 / n1 + 1 / n2)
                                list(g = g, v = 1 / n1 + 1 / n2 + g^2 / (2 * (n1 + n2))) }
de_pd <- function(x, ph, cs, adjust_cells, batch = NULL, keep = rep(TRUE, nrow(ph))) {
  df <- data.frame(grp = factor(ph$grp, levels = c("CTRL", "PD")), sex = factor(ph$sex_expr))
  if (!is.null(batch)) { b <- as.character(ph[[batch]]); tb <- table(b); b[b %in% names(tb)[tb < 3]] <- "rare"; df$batch <- factor(b) }
  if (adjust_cells) df <- cbind(df, cs[, CELL_COVS])
  ok <- keep & ph$grp %in% c("PD", "CTRL") & complete.cases(df)
  df <- droplevels(df[ok, , drop = FALSE])
  for (f in c("sex", "batch")) if (f %in% names(df) && nlevels(df[[f]]) < 2) df[[f]] <- NULL
  des <- model.matrix(~ ., df); ne <- nonEstimable(des); if (!is.null(ne)) des <- des[, !colnames(des) %in% ne]
  fit <- eBayes(lmFit(x[, ok], des), robust = TRUE)
  tt <- topTable(fit, coef = "grpPD", number = Inf, sort.by = "none")
  n1 <- sum(df$grp == "PD"); n2 <- sum(df$grp == "CTRL"); h <- hedges(tt$t, n1, n2)
  data.frame(gene = rownames(tt), logFC = tt$logFC, t = tt$t, P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val,
             g = h$g, v = h$v, n1 = n1, n2 = n2)
}
batch_of <- function(g) if (g == "GSE99039") "batch:ch1" else NULL
de_adj <- de_raw <- list()
for (g in names(dat)) {
  de_raw[[g]] <- de_pd(dat[[g]]$x, dat[[g]]$ph, dat[[g]]$cs, FALSE, batch_of(g))
  de_adj[[g]] <- de_pd(dat[[g]]$x, dat[[g]]$ph, dat[[g]]$cs, TRUE,  batch_of(g))
  write.csv(de_adj[[g]], file.path(OUT, paste0(g, "__PD_vs_CTRL__cellAdjusted.csv")), row.names = FALSE)
  message(sprintf("[%s] PD vs CTRL genes p<0.01: unadjusted %d -> cell-adjusted %d | FDR<0.05: %d -> %d", g,
                  sum(de_raw[[g]]$P.Value < 0.01), sum(de_adj[[g]]$P.Value < 0.01),
                  sum(de_raw[[g]]$adj.P.Val < 0.05), sum(de_adj[[g]]$adj.P.Val < 0.05)))
}
meta_re <- function(tabs) {
  genes <- names(which(table(unlist(lapply(tabs, `[[`, "gene"))) >= 2))
  G <- sapply(tabs, function(t) t$g[match(genes, t$gene)]); V <- sapply(tabs, function(t) t$v[match(genes, t$gene)])
  r <- t(vapply(seq_along(genes), function(i) { ok <- !is.na(G[i, ])
    f <- tryCatch(rma(G[i, ok], V[i, ok], method = "REML", control = list(stepadj = 0.5, maxiter = 1000)),
                  error = function(e) tryCatch(rma(G[i, ok], V[i, ok], method = "DL"), error = function(e) NULL))
    if (is.null(f)) rep(NA, 4) else c(f$beta[1], f$zval, f$pval, f$I2) }, numeric(4)))
  out <- data.frame(gene = genes, g = r[, 1], z = r[, 2], p = r[, 3], I2 = r[, 4]); out$fdr <- p.adjust(out$p, "BH"); out
}
message("\n[meta] cell-adjusted blood meta-analysis (3 cohorts)...")
mba <- meta_re(de_adj)
write.csv(mba[order(mba$p), ], file.path(OUT, "meta_blood_cellAdjusted.csv"), row.names = FALSE)
mb  <- read.csv("results/meta/meta_blood.csv")
msn <- read.csv("results/meta/meta_SN.csv")
gc0 <- read.csv("results/concordance/genes_blood_vs_SN.csv")
conc75 <- subset(gc0, p_blood < 0.05 & p_SN < 0.05 & sign(g_blood) == sign(g_SN))

m1 <- merge(mb[, c("gene", "g", "z", "p")], mba[, c("gene", "g", "z", "p")], by = "gene", suffixes = c("_raw", "_adj"))
m75 <- merge(conc75[, c("gene", "g_blood", "g_SN")], mba[, c("gene", "g", "p")], by = "gene")
surv <- sum(m75$p < 0.05 & sign(m75$g) == sign(m75$g_blood))
ms <- merge(mba[, c("gene", "g", "p")], msn[, c("gene", "g", "p")], by = "gene", suffixes = c("_blood", "_SN"))
both <- ms$p_blood < 0.05 & ms$p_SN < 0.05
same <- sum(sign(ms$g_blood[both]) == sign(ms$g_SN[both]))
adj_sum <- data.frame(
  spearman_raw_vs_adjusted_z = cor(m1$z_raw, m1$z_adj, method = "spearman", use = "complete"),
  blood_genes_p_lt_0.001_raw = sum(mb$p < 0.001, na.rm = TRUE), blood_genes_p_lt_0.001_adj = sum(mba$p < 0.001, na.rm = TRUE),
  blood_genes_fdr_lt_0.05_raw = sum(mb$fdr < 0.05, na.rm = TRUE), blood_genes_fdr_lt_0.05_adj = sum(mba$fdr < 0.05, na.rm = TRUE),
  concordant75_n = nrow(conc75), concordant75_survive_p05_same_dir = surv,
  bloodSN_both_p05_after_adjust = sum(both), bloodSN_same_direction = same,
  bloodSN_pct_same = round(100 * same / max(sum(both), 1), 1),
  bloodSN_binom_p = if (sum(both)) binom.test(same, sum(both))$p.value else NA)
write.csv(adj_sum, file.path(OUT, "cell_adjustment_summary.csv"), row.names = FALSE)
m75$survives <- m75$p < 0.05 & sign(m75$g) == sign(m75$g_blood)
# how strongly each concordant gene tracks blood-cell scores in GSE99039 controls
ctl <- dat$GSE99039$ph$grp == "CTRL"
m75 <- cbind(m75, t(sapply(m75$gene, function(gn) if (gn %in% rownames(dat$GSE99039$x))
  sapply(c(names(MARKERS), "NLR_proxy"), function(ct) cor(dat$GSE99039$x[gn, ctl], dat$GSE99039$cs[ctl, ct], use = "complete"))
  else rep(NA, length(MARKERS) + 1))))
write.csv(m75[order(!m75$survives, m75$p), ], file.path(OUT, "concordant_genes_after_cell_adjustment.csv"), row.names = FALSE)
message("\nCell adjustment summary:"); print(t(adj_sum))

## ---- 4. ML panel vs blood-cell composition ----------------------------------
LOCKED <- readLines("results/ml/locked_model.txt")[1]
sc <- read.csv("results/ml/panel_scores_all_samples.csv")
sc$score <- sc[[LOCKED]]
pc <- merge(sc[, c("cohort", "sample_id", "grp", "set", "score")],
            cell_tab[, c("cohort", "sample_id", CELL_COVS, "NLR_proxy")], by = c("cohort", "sample_id"))
trn <- pc$cohort == "GSE99039" & pc$set == "TRAINING" & pc$grp %in% c("PD", "CTRL")
trn_df <- pc[trn, ]; trn_df$y <- as.integer(trn_df$grp == "PD")
f_cells <- glm(as.formula(paste("y ~", paste(CELL_COVS, collapse = " + "))), trn_df, family = binomial)
f_both  <- glm(as.formula(paste("y ~ score +", paste(CELL_COVS, collapse = " + "))), trn_df, family = binomial)
f_resid <- lm(as.formula(paste("score ~", paste(CELL_COVS, collapse = " + "))), trn_df)
pc$cells_only  <- predict(f_cells, pc)
pc$panel_cells <- predict(f_both, pc)
pc$panel_resid <- pc$score - predict(f_resid, pc)
write.csv(pc, file.path(OUT, "panel_vs_cells_scores.csv"), row.names = FALSE)

contr <- list(list("GSE99039", "TEST", "PD", "CTRL"), list("GSE99039", c("VALIDATION", "TEST"), "HD", "CTRL"),
              list("GSE99039", c("VALIDATION", "TEST"), "ATYP", "CTRL"), list("GSE99039", c("VALIDATION", "TEST"), "GPD", "CTRL"),
              list("GSE6613", "external", "PD", "CTRL"), list("GSE6613", "external", "NDC", "CTRL"),
              list("GSE72267", "external", "PD", "CTRL"), list("GSE63061", "external", "AD", "CTRL"),
              list("GSE63060", "external", "AD", "CTRL"), list("GSE112676", "external", "ALS", "CTRL"))
auc_rows <- list()
for (cc in contr) {
  s <- pc[pc$cohort == cc[[1]] & pc$set %in% cc[[2]], ]
  if (!nrow(s)) next
  for (v in c("score", "cells_only", "panel_cells", "panel_resid")) {
    a <- auc_ci(s[[v]], s$grp, cc[[3]], cc[[4]])
    auc_rows[[length(auc_rows) + 1]] <- data.frame(cohort = cc[[1]], contrast = paste(cc[[3]], "vs", cc[[4]]),
      predictor = c(score = "panel (as locked)", cells_only = "blood-cell scores only",
                    panel_cells = "panel + cell scores", panel_resid = "panel residualised on cells")[v],
      n_case = sum(s$grp == cc[[3]]), n_control = sum(s$grp == cc[[4]]), AUC = a[1], CI_low = a[2], CI_high = a[3])
  }
}
auc_cells <- do.call(rbind, auc_rows)
write.csv(auc_cells, file.path(OUT, "auc_panel_vs_cells.csv"), row.names = FALSE)
rcor <- do.call(rbind, lapply(split(pc[pc$grp == "CTRL", ], pc$cohort[pc$grp == "CTRL"]), function(s)
  data.frame(cohort = s$cohort[1], t(sapply(c(CELL_COVS, "NLR_proxy"), function(ct) cor(s$score, s[[ct]], method = "spearman", use = "complete"))))))
write.csv(rcor, file.path(OUT, "panel_score_vs_cells_in_controls.csv"), row.names = FALSE)
message("\nPanel score vs cell scores in controls (Spearman):"); print(rcor, row.names = FALSE)

## ---- 5. Drug-naive (GSE72267) and genetic-PD sensitivity --------------------
first_or_na <- function(v) if (length(v)) v[1] else NA
dn <- merge(de_raw$GSE72267[, c("gene", "t")], de_raw$GSE99039[, c("gene", "t")], by = "gene", suffixes = c("_naive", "_99039"))
dn75 <- dn[dn$gene %in% conc75$gene, ]
dn75$g_blood <- conc75$g_blood[match(dn75$gene, conc75$gene)]
drug <- data.frame(
  spearman_GSE72267_vs_GSE99039_t = cor(dn$t_naive, dn$t_99039, method = "spearman"),
  concordant75_in_GSE72267 = nrow(dn75),
  concordant75_same_direction_in_drugnaive = sum(sign(dn75$t_naive) == sign(dn75$g_blood)),
  binom_p = if (nrow(dn75)) binom.test(sum(sign(dn75$t_naive) == sign(dn75$g_blood)), nrow(dn75))$p.value else NA,
  panel_AUC_drugnaive = first_or_na(subset(auc_cells, cohort == "GSE72267" & predictor == "panel (as locked)")$AUC),
  panel_resid_AUC_drugnaive = first_or_na(subset(auc_cells, cohort == "GSE72267" & predictor == "panel residualised on cells")$AUC),
  NLR_d_drugnaive = first_or_na(subset(cell_diff, cohort == "GSE72267" & cell == "NLR_proxy" & contrast == "PD vs CTRL")$cohens_d))
write.csv(drug, file.path(OUT, "drugnaive_GSE72267_summary.csv"), row.names = FALSE)

ph99 <- dat$GSE99039$ph
mut <- ph99[["genetic (mutated pd genes):ch1"]]
carrier <- ph99$grp == "PD" & !is.na(mut) & !toupper(trimws(mut)) %in% c("", "NONE", "NA", "-", "N/A", "NO")
de_nogen <- de_pd(dat$GSE99039$x, ph99, dat$GSE99039$cs, FALSE, "batch:ch1", keep = !carrier)
gen <- data.frame(IPD_with_listed_mutation_removed = sum(carrier),
                  spearman_t_vs_full = cor(de_nogen$t, de_raw$GSE99039$t[match(de_nogen$gene, de_raw$GSE99039$gene)], method = "spearman"),
                  genes_p_lt_0.01_full = sum(de_raw$GSE99039$P.Value < 0.01), genes_p_lt_0.01_noncarriers = sum(de_nogen$P.Value < 0.01),
                  GPD_vs_CTRL_panel_AUC = first_or_na(subset(auc_cells, contrast == "GPD vs CTRL" & predictor == "panel (as locked)")$AUC))
write.csv(gen, file.path(OUT, "genetic_pd_sensitivity.csv"), row.names = FALSE)
message("\nDrug-naive check:"); print(t(drug)); message("Genetic-PD sensitivity:"); print(t(gen))

## ---- 6. Figures (300 dpi) ---------------------------------------------------
cl <- subset(cell_tab, grp %in% c("CTRL", "PD", "HD", "ATYP", "AD", "ALS", "NDC"))
cl$grp <- factor(cl$grp, levels = c("CTRL", "PD", "HD", "ATYP", "NDC", "AD", "ALS"))
p1 <- ggplot(cl, aes(grp, NLR_proxy, fill = grp == "CTRL")) + geom_boxplot(outlier.size = 0.4, width = 0.7) +
  facet_wrap(~ cohort, scales = "free_x", nrow = 1) +
  scale_fill_manual(values = c(`TRUE` = "grey85", `FALSE` = "#F4A582"), guide = "none") +
  labs(title = "Neutrophil-to-lymphocyte proxy (marker-gene score) by diagnosis", x = NULL,
       y = "Neutrophil - lymphocyte score") + theme_bw(base_size = 9)
ggsave(file.path(OUT, "nlr_proxy_by_diagnosis.png"), p1, width = 10, height = 3.6, dpi = 300)
p2 <- ggplot(m1, aes(z_raw, z_adj)) + geom_abline(linetype = 2, colour = "grey60") +
  geom_point(size = 0.4, alpha = 0.4) +
  geom_point(data = merge(m1, conc75["gene"]), colour = "#B2182B", size = 1) +
  labs(title = "Blood meta-analysis before vs after blood-cell adjustment",
       subtitle = sprintf("Spearman rho = %.2f; red = 75 blood-SN concordant genes (%d keep p<0.05, same sign)",
                          adj_sum$spearman_raw_vs_adjusted_z, surv),
       x = "Meta z, unadjusted", y = "Meta z, adjusted for cell scores") + coord_equal() + theme_bw(base_size = 9)
ggsave(file.path(OUT, "meta_before_after_cell_adjustment.png"), p2, width = 5.5, height = 5.5, dpi = 300)
p3 <- ggplot(auc_cells, aes(AUC, interaction(contrast, cohort, sep = "  "), colour = predictor)) +
  geom_vline(xintercept = 0.5, linetype = 2, colour = "grey50") +
  geom_point(position = position_dodge(width = 0.6), size = 1.6) +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), position = position_dodge(width = 0.6), height = 0.3) +
  labs(title = "Does the panel add anything beyond blood-cell composition?", x = "AUC (DeLong 95% CI)", y = NULL,
       colour = NULL) + theme_bw(base_size = 8) + theme(legend.position = "bottom")
ggsave(file.path(OUT, "auc_panel_vs_cells.png"), p3, width = 7.5, height = 6, dpi = 300)

writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_05.txt"))
message("\nDone. Key files: results/deconv/cell_adjustment_summary.csv, auc_panel_vs_cells.csv,\n",
        "drugnaive_GSE72267_summary.csv, genetic_pd_sensitivity.csv, concordant_genes_after_cell_adjustment.csv")
