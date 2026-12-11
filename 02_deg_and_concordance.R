# =============================================================================
# 02_deg_and_concordance.R
# Project : Parkinson's disease blood-signature specificity vs substantia nigra
# Step 02 : (1) apply the QC exclusions confirmed after Script 01
#           (2) fix GSE20292's mixed log scale, quantile-normalise, filter
#           (3) limma per cohort (sex + batch + age where available)
#           (4) random-effects meta-analysis per tissue (metafor, Hedges' g)
#           (5) blood-vs-brain concordance: Spearman, direction agreement,
#               two-sided RRHO2 map
#           (6) Braak-stage trend in GSE49036
#           (7) specificity check vs Huntington's, atypical PD and Alzheimer's
#
# Input   : data/processed/<GSE>_genes.rds from Script 01
# RAM     : one cohort in memory at a time (< 1.5 GB)
# Run     : Rscript 02_deg_and_concordance.R      (from the project folder)
# Outputs : results/deg/, results/meta/, results/concordance/, results/braak/,
#           results/qc/exclusions_applied.csv, results/qc/sessionInfo_02.txt
# =============================================================================

## ---- 0. Settings ------------------------------------------------------------
set.seed(2026)
options(stringsAsFactors = FALSE)
FDR_CUT        <- 0.05
MIN_COHORTS    <- 2       # a gene enters a meta-analysis if present in >= 2 cohorts
EXPR_KEEP_FRAC <- 0.75    # keep the 75% most-expressed genes in each cohort
IAC_Z_CUT      <- -4      # severe outlier: mean inter-array correlation robust z < -4
RRHO_STEPS     <- 100     # grid resolution per RRHO2 quadrant

for (p in c("limma", "metafor", "ggplot2")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    if (p == "limma") {
      if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
      BiocManager::install("limma", update = FALSE, ask = FALSE)
    } else install.packages(p)
  }
}
suppressPackageStartupMessages({ library(limma); library(metafor); library(ggplot2) })

for (d in c("results/deg", "results/meta", "results/concordance", "results/braak", "results/qc"))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

## ---- 1. Exclusions confirmed from Script 01 QC (11 Dec 2026) ----------------
# Sex: recorded sex contradicts XIST / Y-gene expression, or both signals high
# (possible mixed sample). Array-distribution flags from Script 01 are NOT
# excluded: they were scale artefacts (GSE20292) or < 0.75 log2 shifts that
# quantile normalisation removes. A correlation check below catches severe ones.
EXCLUDE <- list(
  GSE99039 = c(  # 17 recorded-vs-expressed sex mismatches
               "GSM2630795","GSM2630804","GSM2630805","GSM2630806","GSM2630818",
               "GSM2630884","GSM2630927","GSM2630955","GSM2630981","GSM2630993",
               "GSM2630995","GSM2630997","GSM2631086","GSM2631190","GSM2631219",
               "GSM2631238","GSM2631273",
                 # 3 ambiguous (XIST and Y genes both high)
               "GSM2630977","GSM2631027","GSM2631212"),
  GSE20292 = c("GSM508716"),             # recorded M, expresses female (after scale fix)
  GSE20141 = c("GSM503962"),             # XIST and Y genes both high
  GSE63061 = c("GSM1539443","GSM1539594","GSM1539696","GSM1539722","GSM1539738"),
  # GSE63060: 46 CONTROLS in two consecutive accession blocks have sex labels
  # that are all inverted relative to expression -> block-level metadata error.
  # Their diagnosis labels may be misaligned too, so they are removed.
  GSE63060 = c("GSM1539119","GSM1539124","GSM1539125","GSM1539126","GSM1539129",
               "GSM1539131","GSM1539140","GSM1539141","GSM1539143","GSM1539145",
               "GSM1539147","GSM1539151","GSM1539152","GSM1539157","GSM1539161",
               "GSM1539162","GSM1539163","GSM1539164","GSM1539168","GSM1539169",
               "GSM1539170","GSM1539171","GSM1539172","GSM1539173","GSM1539174",
               "GSM1539175","GSM1539176","GSM1539177","GSM1539180","GSM1539181",
               "GSM1539182","GSM1539183","GSM1539333","GSM1539337","GSM1539341",
               "GSM1539342","GSM1539344","GSM1539347","GSM1539348","GSM1539349",
               "GSM1539351","GSM1539360","GSM1539361","GSM1539362","GSM1539363",
               "GSM1539365")
)

## ---- 2. Cohort configuration ------------------------------------------------
# map: GEO label -> analysis group. Labels not in map are dropped.
cfg <- list(
  GSE99039 = list(tissue = "blood",
    map = c(IPD = "PD", CONTROL = "CTRL", HD = "HD", HD_HD_BATCH = "HD",
            MSA = "ATYP", PSP = "ATYP", CBD = "ATYP", ATYPICAL_PD = "ATYP", GPD = "GPD"),
    contrasts = c(PD_vs_CTRL = "PD-CTRL", HD_vs_CTRL = "HD-CTRL", ATYP_vs_CTRL = "ATYP-CTRL",
                  PD_vs_HD = "PD-HD", PD_vs_ATYP = "PD-ATYP", GPD_vs_CTRL = "GPD-CTRL"),
    age = NULL,               # age missing for 274/558: used in a sensitivity model only
    age_sens = "age at exam:ch1", batch = "batch:ch1"),
  GSE6613 = list(tissue = "blood",
    map = c("Parkinson's disease" = "PD", "healthy control" = "CTRL",
            "neurological disease control" = "NDC"),
    contrasts = c(PD_vs_CTRL = "PD-CTRL", NDC_vs_CTRL = "NDC-CTRL", PD_vs_NDC = "PD-NDC")),
  GSE72267 = list(tissue = "blood",
    map = c("Parkinson's disease" = "PD", Healthy = "CTRL"),
    contrasts = c(PD_vs_CTRL = "PD-CTRL")),
  GSE49036 = list(tissue = "SN",
    map = c("Parkinson's disease" = "PD", control = "CTRL", "incidental Lewy body disease" = "ILBD"),
    contrasts = c(PD_vs_CTRL = "PD-CTRL", ILBD_vs_CTRL = "ILBD-CTRL")),
  GSE20292 = list(tissue = "SN",
    map = c("Parkinsons disease" = "PD", Control = "CTRL"),
    contrasts = c(PD_vs_CTRL = "PD-CTRL"), age = "age:ch1"),
  GSE20141 = list(tissue = "SN",
    map = c("Parkinson's disease" = "PD", control = "CTRL"),
    contrasts = c(PD_vs_CTRL = "PD-CTRL")),
  GSE7621 = list(tissue = "SN",
    map = c("Parkinson's Disease" = "PD", "Old Control" = "CTRL"),
    contrasts = c(PD_vs_CTRL = "PD-CTRL")),
  GSE63061 = list(tissue = "blood_AD",
    map = c(AD = "AD", CTL = "CTRL"), contrasts = c(AD_vs_CTRL = "AD-CTRL"), age = "age:ch1"),
  GSE63060 = list(tissue = "blood_AD",
    map = c(AD = "AD", CTL = "CTRL"), contrasts = c(AD_vs_CTRL = "AD-CTRL"), age = "age:ch1")
)
META_SETS <- list(
  blood       = c("GSE99039", "GSE6613", "GSE72267"),
  SN          = c("GSE49036", "GSE20292", "GSE20141"),            # primary
  SN_plus7621 = c("GSE49036", "GSE20292", "GSE20141", "GSE7621")  # sensitivity
)
Y_GENES <- c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y")

## ---- 3. Helpers -------------------------------------------------------------
excl_log <- list()

# Arrays left double-logged by Script 01 (GSE20292): median < 5 while others > 6
fix_mixed_scale <- function(x, gse) {
  med <- apply(x, 2, median, na.rm = TRUE)
  if (any(med < 5) && any(med > 6) && diff(range(med)) > 3) {
    low <- med < 5
    x[, low] <- 2^x[, low]
    message(sprintf("  [%s] scale fix: %d double-logged arrays restored (2^x)", gse, sum(low)))
  }
  x
}

expr_sex <- function(x) {
  y <- intersect(Y_GENES, rownames(x))
  if (!"XIST" %in% rownames(x) || length(y) < 2) return(rep(NA_character_, ncol(x)))
  s   <- colMeans(x[y, , drop = FALSE], na.rm = TRUE) - x["XIST", ]
  out <- rep(NA_character_, length(s)); ok <- !is.na(s)
  if (sum(ok) < 4) return(out)
  km  <- kmeans(s[ok], centers = c(min(s[ok]), max(s[ok])))
  out[ok] <- ifelse(km$cluster == which.max(km$centers), "M", "F")
  out
}

iac_outliers <- function(x) {
  if (ncol(x) < 6) return(character(0))
  v   <- apply(x, 1, var, na.rm = TRUE)
  top <- x[order(v, decreasing = TRUE)[seq_len(min(5000, nrow(x)))], ]
  ic  <- cor(top, use = "pairwise.complete.obs"); diag(ic) <- NA
  m   <- rowMeans(ic, na.rm = TRUE)
  z   <- (m - median(m)) / (mad(m) + 1e-12)
  colnames(x)[z < IAC_Z_CUT]
}

hedges_g <- function(t, n1, n2) {
  d <- t * sqrt(1 / n1 + 1 / n2)
  J <- 1 - 3 / (4 * (n1 + n2) - 9)
  g <- J * d
  list(g = g, v = 1 / n1 + 1 / n2 + g^2 / (2 * (n1 + n2)))
}

load_cohort <- function(gse) {
  obj <- readRDS(file.path("data/processed", paste0(gse, "_genes.rds")))
  x <- obj$expr; ph <- obj$pheno
  stopifnot(identical(colnames(x), ph$sample_id))
  x <- fix_mixed_scale(x, gse)
  x <- normalizeBetweenArrays(x, method = "quantile")
  ph$sex_expr <- expr_sex(x)                       # before filtering (keeps XIST)

  ex <- intersect(EXCLUDE[[gse]], ph$sample_id)
  if (length(EXCLUDE[[gse]]) && length(ex) != length(EXCLUDE[[gse]]))
    warning(gse, ": some listed exclusions not found: ",
            paste(setdiff(EXCLUDE[[gse]], ph$sample_id), collapse = ", "))
  map <- cfg[[gse]]$map
  ph$grp <- unname(map[ph$group])
  keep <- !(ph$sample_id %in% ex) & !is.na(ph$grp)
  x <- x[, keep, drop = FALSE]; ph <- ph[keep, , drop = FALSE]

  # Gene filter: drop genes with > 20% NA, keep the most-expressed fraction
  x <- x[rowMeans(is.na(x)) <= 0.2, , drop = FALSE]
  am <- rowMeans(x, na.rm = TRUE)
  x <- x[am >= quantile(am, 1 - EXPR_KEEP_FRAC), , drop = FALSE]

  # Severe outliers by inter-array correlation
  iac <- iac_outliers(x)
  if (length(iac)) {
    message("  [", gse, "] severe IAC outliers removed: ", paste(iac, collapse = ", "))
    keep2 <- !(colnames(x) %in% iac); x <- x[, keep2, drop = FALSE]; ph <- ph[keep2, , drop = FALSE]
  }
  if (length(c(ex, iac))) excl_log[[gse]] <<- data.frame(
    gse = gse, sample_id = c(ex, iac),
    reason = c(rep("QC list (sex mismatch / ambiguous / label block)", length(ex)),
               rep("severe inter-array correlation outlier", length(iac))))
  message(sprintf("  [%s] analysed: %d arrays, %d genes | groups: %s", gse, ncol(x), nrow(x),
                  paste(names(table(ph$grp)), table(ph$grp), sep = "=", collapse = " ")))
  list(x = x, ph = ph)
}

# limma fit with sex, optional age, optional batch; returns one table per contrast
run_limma <- function(x, ph, gse, contrasts, age_col = NULL, batch_col = NULL, tag = "") {
  dat <- data.frame(grp = factor(ph$grp))
  covs <- character(0)
  if (length(unique(na.omit(ph$sex_expr))) == 2) {
    dat$sex <- factor(ph$sex_expr); covs <- c(covs, "sex")
  }
  if (!is.null(age_col) && age_col %in% names(ph)) {
    dat$age <- suppressWarnings(as.numeric(ph[[age_col]])); covs <- c(covs, "age")
  }
  if (!is.null(batch_col) && batch_col %in% names(ph)) {
    b <- as.character(ph[[batch_col]]); tb <- table(b)
    b[b %in% names(tb)[tb < 3]] <- "rare"            # merge batches with < 3 arrays
    dat$batch <- factor(b); covs <- c(covs, "batch")
  }
  ok <- complete.cases(dat)
  if (any(!ok)) message(sprintf("  [%s%s] %d arrays dropped for missing covariates", gse, tag, sum(!ok)))
  dat <- droplevels(dat[ok, , drop = FALSE]); x <- x[, ok, drop = FALSE]
  form <- as.formula(paste("~ 0 + grp", if (length(covs)) paste("+", paste(covs, collapse = " + "))))
  design <- model.matrix(form, dat)
  colnames(design) <- make.names(sub("^grp", "", colnames(design)))
  ne <- nonEstimable(design)
  if (!is.null(ne)) { design <- design[, !colnames(design) %in% ne, drop = FALSE]
                      message("  [", gse, tag, "] dropped non-estimable: ", paste(ne, collapse = ", ")) }
  fit <- lmFit(x, design)
  out <- list()
  for (cn in names(contrasts)) {
    lv <- strsplit(contrasts[[cn]], "-")[[1]]
    if (!all(lv %in% colnames(design))) { message("  [", gse, "] skip ", cn, " (group missing)"); next }
    n1 <- sum(dat$grp == lv[1]); n2 <- sum(dat$grp == lv[2])
    cm <- makeContrasts(contrasts = contrasts[[cn]], levels = design)
    f2 <- eBayes(contrasts.fit(fit, cm), robust = TRUE)
    tt <- topTable(f2, number = Inf, sort.by = "none")
    hg <- hedges_g(tt$t, n1, n2)
    res <- data.frame(gene = rownames(tt), logFC = tt$logFC, AveExpr = tt$AveExpr, t = tt$t,
                      P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val, g = hg$g, v = hg$v,
                      n1 = n1, n2 = n2)
    write.csv(res, file.path("results/deg", sprintf("%s__%s%s.csv", gse, cn, tag)), row.names = FALSE)
    message(sprintf("  [%s] %s%s: n=%d vs %d | FDR<%.2f: %d genes (up %d, down %d)", gse, cn, tag, n1, n2,
                    FDR_CUT, sum(res$adj.P.Val < FDR_CUT), sum(res$adj.P.Val < FDR_CUT & res$logFC > 0),
                    sum(res$adj.P.Val < FDR_CUT & res$logFC < 0)))
    out[[cn]] <- res
  }
  list(res = out, covariates = covs, design_cols = ncol(design))
}

## ---- 4. Per-cohort limma ----------------------------------------------------
deg <- list(); design_log <- list()
braak <- NULL
for (gse in names(cfg)) {
  f <- file.path("data/processed", paste0(gse, "_genes.rds"))
  if (!file.exists(f)) { message("\n[", gse, "] no processed file - skipped"); next }
  message("\n==== [", gse, "] ", cfg[[gse]]$tissue, " ====")
  co <- load_cohort(gse)
  r  <- run_limma(co$x, co$ph, gse, cfg[[gse]]$contrasts,
                  age_col = cfg[[gse]]$age, batch_col = cfg[[gse]]$batch)
  deg[[gse]] <- r$res
  design_log[[gse]] <- data.frame(gse = gse, tissue = cfg[[gse]]$tissue, n_arrays = ncol(co$x),
                                  n_genes = nrow(co$x), covariates = paste(r$covariates, collapse = "+"))

  # Age sensitivity model on complete cases (GSE99039)
  if (!is.null(cfg[[gse]]$age_sens))
    run_limma(co$x, co$ph, gse, cfg[[gse]]$contrasts["PD_vs_CTRL"],
              age_col = cfg[[gse]]$age_sens, batch_col = cfg[[gse]]$batch, tag = "__ageSens")

  # Braak-stage trend (GSE49036): CTRL=0, Braak 1-2=1, 3-4=2, 5-6=3 (iLBD included)
  if (gse == "GSE49036") {
    bs <- c(CTRL = 0, BR12 = 1, BR34 = 2, BR56 = 3)[co$ph[["braak stage:ch1"]]]
    dat <- data.frame(braak = bs, sex = factor(co$ph$sex_expr))
    ok <- !is.na(dat$braak)
    des <- model.matrix(~ braak + sex, dat[ok, ])
    fb  <- eBayes(lmFit(co$x[, ok], des), robust = TRUE)
    tb  <- topTable(fb, coef = "braak", number = Inf, sort.by = "none")
    braak <- data.frame(gene = rownames(tb), slope = tb$logFC, t = tb$t,
                        P.Value = tb$P.Value, adj.P.Val = tb$adj.P.Val)
    write.csv(braak, "results/braak/GSE49036_braak_trend.csv", row.names = FALSE)
    message(sprintf("  [GSE49036] Braak trend (n=%d): FDR<%.2f: %d genes", sum(ok), FDR_CUT,
                    sum(braak$adj.P.Val < FDR_CUT)))
  }
  rm(co, r); invisible(gc())
}
write.csv(do.call(rbind, design_log), "results/qc/design_summary_02.csv", row.names = FALSE)
write.csv(do.call(rbind, excl_log),   "results/qc/exclusions_applied.csv", row.names = FALSE)

## ---- 5. Random-effects meta-analysis per tissue -----------------------------
run_meta <- function(gses, contrast = "PD_vs_CTRL", label) {
  tabs <- lapply(gses, function(g) deg[[g]][[contrast]])
  names(tabs) <- gses
  tabs <- tabs[!vapply(tabs, is.null, logical(1))]
  genes <- table(unlist(lapply(tabs, `[[`, "gene")))
  genes <- names(genes)[genes >= MIN_COHORTS]
  G <- sapply(tabs, function(t) t$g[match(genes, t$gene)])
  V <- sapply(tabs, function(t) t$v[match(genes, t$gene)])
  message(sprintf("\n[meta %s] %d cohorts, %d genes - fitting REML models...", label, length(tabs), length(genes)))
  res <- t(vapply(seq_along(genes), function(i) {
    ok <- !is.na(G[i, ])
    fit <- tryCatch(rma(yi = G[i, ok], vi = V[i, ok], method = "REML",
                        control = list(stepadj = 0.5, maxiter = 1000)),
                    error = function(e) tryCatch(rma(yi = G[i, ok], vi = V[i, ok], method = "DL"),
                                                 error = function(e) NULL))
    if (is.null(fit)) return(c(NA, NA, NA, NA, NA, NA, sum(ok), NA))
    c(fit$beta[1], fit$se, fit$zval, fit$pval, fit$tau2, fit$I2, sum(ok),
      max(sum(G[i, ok] > 0), sum(G[i, ok] < 0)))
  }, numeric(8)))
  out <- data.frame(gene = genes, res)
  names(out)[-1] <- c("g", "se", "z", "p", "tau2", "I2", "k", "n_same_dir")
  out$fdr <- p.adjust(out$p, "BH")
  out <- cbind(out, setNames(as.data.frame(G), paste0("g_", colnames(G))))
  write.csv(out[order(out$p), ], file.path("results/meta", paste0("meta_", label, ".csv")), row.names = FALSE)
  message(sprintf("[meta %s] FDR<%.2f: %d genes (up %d, down %d)", label, FDR_CUT,
                  sum(out$fdr < FDR_CUT, na.rm = TRUE), sum(out$fdr < FDR_CUT & out$g > 0, na.rm = TRUE),
                  sum(out$fdr < FDR_CUT & out$g < 0, na.rm = TRUE)))
  out
}
meta <- lapply(names(META_SETS), function(s) run_meta(META_SETS[[s]], label = s))
names(meta) <- names(META_SETS)

## ---- 6. Blood vs brain concordance ------------------------------------------
# Two-sided RRHO2 (Cahill et al. 2018): hypergeometric overlap of ranked
# up- and down-regulated genes in four quadrants.
rrho2 <- function(s1, s2, steps = RRHO_STEPS) {
  genes <- intersect(names(s1), names(s2)); s1 <- s1[genes]; s2 <- s2[genes]; N <- length(genes)
  ord <- function(s, up) names(sort(s[if (up) s > 0 else s < 0], decreasing = up))
  quad <- function(a, b, lab) {
    if (length(a) < 10 || length(b) < 10) return(NULL)
    ba <- unique(round(seq(1, length(a), length.out = min(steps, length(a)))))
    bb <- unique(round(seq(1, length(b), length.out = min(steps, length(b)))))
    pa <- match(genes, a); pb <- match(genes, b); ok <- !is.na(pa) & !is.na(pb)
    pa <- pa[ok]; pb <- pb[ok]
    M <- t(vapply(ba, function(i) {
      ov <- findInterval(bb, sort(pb[pa <= i]))
      -phyper(ov - 1, i, N - i, bb, lower.tail = FALSE, log.p = TRUE) / log(10)
    }, numeric(length(bb))))
    data.frame(quadrant = lab, i = rep(seq_along(ba), times = length(bb)) / length(ba),
               j = rep(seq_along(bb), each = length(ba)) / length(bb), mlog10p = as.vector(M))
  }
  rbind(quad(ord(s1, TRUE),  ord(s2, TRUE),  "up_blood / up_SN"),
        quad(ord(s1, FALSE), ord(s2, FALSE), "down_blood / down_SN"),
        quad(ord(s1, TRUE),  ord(s2, FALSE), "up_blood / down_SN"),
        quad(ord(s1, FALSE), ord(s2, TRUE),  "down_blood / up_SN"))
}

concordance <- function(mb, ms, label) {
  m <- merge(mb[, c("gene", "g", "z", "p", "fdr")], ms[, c("gene", "g", "z", "p", "fdr")],
             by = "gene", suffixes = c("_blood", "_SN"))
  m <- m[complete.cases(m), ]
  sp <- cor.test(m$z_blood, m$z_SN, method = "spearman", exact = FALSE)
  dir_test <- function(sel, name) {
    n <- sum(sel); same <- sum(sign(m$g_blood[sel]) == sign(m$g_SN[sel]))
    bt <- if (n > 0) binom.test(same, n, 0.5)$p.value else NA
    data.frame(comparison = label, gene_set = name, n_genes = n, same_direction = same,
               pct_same = round(100 * same / max(n, 1), 1), binom_p = bt)
  }
  top200 <- rank(m$p_blood) <= 200
  dirs <- rbind(dir_test(m$fdr_blood < FDR_CUT, "blood FDR<0.05"),
                dir_test(m$fdr_blood < FDR_CUT & m$p_SN < 0.05, "blood FDR<0.05 & SN p<0.05"),
                dir_test(top200, "top 200 blood genes"),
                dir_test(m$p_blood < 0.05 & m$p_SN < 0.05, "blood p<0.05 & SN p<0.05"))
  m$class <- with(m, ifelse(fdr_blood < FDR_CUT & p_SN < 0.05 & sign(g_blood) == sign(g_SN), "shared_concordant",
                     ifelse(fdr_blood < FDR_CUT & p_SN < 0.05, "shared_discordant",
                     ifelse(fdr_blood < FDR_CUT & p_SN >= 0.05, "blood_only",
                     ifelse(fdr_SN < FDR_CUT & p_blood >= 0.05, "brain_only", "neither")))))
  write.csv(m[order(m$p_blood), ], file.path("results/concordance", paste0("genes_", label, ".csv")), row.names = FALSE)

  rr <- rrho2(setNames(sign(m$z_blood) * -log10(m$p_blood), m$gene),
              setNames(sign(m$z_SN) * -log10(m$p_SN), m$gene))
  write.csv(rr, file.path("results/concordance", paste0("rrho2_", label, ".csv")), row.names = FALSE)
  rr_max <- aggregate(mlog10p ~ quadrant, rr, max)
  getq <- function(q) { v <- rr_max$mlog10p[rr_max$quadrant == q]; if (length(v)) v else NA }

  # Figures (300 dpi)
  p1 <- ggplot(m, aes(z_blood, z_SN, colour = class)) +
    geom_hline(yintercept = 0, colour = "grey70") + geom_vline(xintercept = 0, colour = "grey70") +
    geom_point(size = 0.6, alpha = 0.6) +
    scale_colour_manual(values = c(shared_concordant = "#B2182B", shared_discordant = "#2166AC",
                                   blood_only = "#F4A582", brain_only = "#92C5DE", neither = "grey80")) +
    labs(title = paste("Blood vs SN meta-analysis z -", label),
         subtitle = sprintf("Spearman rho = %.3f (p = %.2g), %d genes", sp$estimate, sp$p.value, nrow(m)),
         x = "Blood PD vs control (meta z)", y = "Substantia nigra PD vs control (meta z)", colour = NULL) +
    theme_bw(base_size = 10)
  ggsave(file.path("results/concordance", paste0("scatter_", label, ".png")), p1, width = 6.5, height = 5, dpi = 300)
  p2 <- ggplot(rr, aes(i, j, fill = mlog10p)) + geom_raster() + facet_wrap(~ quadrant, ncol = 2) +
    scale_fill_viridis_c(name = "-log10 p") +
    labs(title = paste("RRHO2 blood vs SN -", label),
         x = "Blood rank (fraction of up or down list)", y = "SN rank (fraction of up or down list)") +
    coord_equal() + theme_bw(base_size = 9)
  ggsave(file.path("results/concordance", paste0("rrho2_", label, ".png")), p2, width = 6.5, height = 6, dpi = 300)

  list(m = m, summary = data.frame(comparison = label, n_genes = nrow(m),
       spearman_rho = unname(sp$estimate), spearman_p = sp$p.value,
       rrho_max_upup = getq("up_blood / up_SN"),
       rrho_max_downdown = getq("down_blood / down_SN"),
       rrho_max_updown = getq("up_blood / down_SN"),
       rrho_max_downup = getq("down_blood / up_SN")),
       directions = dirs)
}

message("\n==== Blood vs brain concordance ====")
cc  <- concordance(meta$blood, meta$SN, "blood_vs_SN")
cc7 <- concordance(meta$blood, meta$SN_plus7621, "blood_vs_SN_plus7621")
conc_sum <- rbind(cc$summary, cc7$summary)
write.csv(conc_sum, "results/concordance/concordance_summary.csv", row.names = FALSE)
write.csv(rbind(cc$directions, cc7$directions), "results/concordance/direction_agreement.csv", row.names = FALSE)
print(conc_sum); print(cc$directions)
print(table(cc$m$class))

## ---- 7. Braak-stage trend of blood-brain genes ------------------------------
if (!is.null(braak)) {
  mb <- merge(cc$m[, c("gene", "g_blood", "z_blood", "class")], braak, by = "gene")
  sp_b <- cor.test(mb$z_blood, mb$t, method = "spearman", exact = FALSE)
  shared <- mb$class == "shared_concordant"
  same <- sum(sign(mb$slope[shared]) == sign(mb$g_blood[shared]))
  braak_sum <- data.frame(
    n_genes = nrow(mb), spearman_blood_z_vs_braak_t = unname(sp_b$estimate), spearman_p = sp_b$p.value,
    n_shared_concordant = sum(shared), shared_same_dir_as_braak = same,
    binom_p = if (sum(shared)) binom.test(same, sum(shared))$p.value else NA,
    shared_braak_p_lt_0.05 = sum(mb$P.Value[shared] < 0.05))
  write.csv(braak_sum, "results/braak/braak_vs_blood_summary.csv", row.names = FALSE)
  write.csv(mb[shared, ][order(mb$P.Value[shared]), ], "results/braak/shared_genes_braak_trend.csv", row.names = FALSE)
  message("\n==== Braak trend (GSE49036) vs blood signature ====")
  print(braak_sum)
}

## ---- 8. Specificity at the expression level ---------------------------------
# Does the PD blood signature resemble other diseases' blood signatures?
# HD and atypical PD share GSE99039's controls (correlation inflated); the
# Alzheimer's cohorts are independent.
spec <- list()
pd <- deg$GSE99039$PD_vs_CTRL
add_spec <- function(lbl, other) {
  if (is.null(other)) return(NULL)
  m <- merge(pd[, c("gene", "t")], other[, c("gene", "t")], by = "gene")
  s <- cor.test(m$t.x, m$t.y, method = "spearman", exact = FALSE)
  data.frame(comparison = paste("GSE99039 PD_vs_CTRL vs", lbl), n_genes = nrow(m),
             spearman_rho = unname(s$estimate), p = s$p.value)
}
spec <- rbind(add_spec("GSE99039 HD_vs_CTRL (shared controls)",   deg$GSE99039$HD_vs_CTRL),
              add_spec("GSE99039 ATYP_vs_CTRL (shared controls)", deg$GSE99039$ATYP_vs_CTRL),
              add_spec("GSE6613 NDC_vs_CTRL (shared controls)",   deg$GSE6613$NDC_vs_CTRL),
              add_spec("GSE63061 AD_vs_CTRL (independent)",       deg$GSE63061$AD_vs_CTRL),
              add_spec("GSE63060 AD_vs_CTRL (independent)",       deg$GSE63060$AD_vs_CTRL))
write.csv(spec, "results/concordance/specificity_correlations.csv", row.names = FALSE)
message("\n==== Specificity (signature correlations) ====")
print(spec)

writeLines(capture.output(sessionInfo()), "results/qc/sessionInfo_02.txt")
message("\nDone. Key files: results/meta/meta_blood.csv, results/meta/meta_SN.csv,\n",
        "results/concordance/concordance_summary.csv, direction_agreement.csv,\n",
        "results/braak/braak_vs_blood_summary.csv, results/concordance/specificity_correlations.csv")
