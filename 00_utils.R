# =============================================================================
# R/00_utils.R  -  shared helpers for Scripts 04-06
# Loads a processed cohort exactly as Script 02 analysed it: scale fix,
# quantile normalisation, and every exclusion in results/qc/exclusions_applied.csv
# (QC list + severe inter-array-correlation outliers).
# =============================================================================
suppressPackageStartupMessages(library(limma))

EXCL_FILE <- "results/qc/exclusions_applied.csv"
Y_GENES   <- c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y")

# GEO label -> analysis group (labels not listed are dropped)
GROUP_MAP <- list(
  GSE99039  = c(IPD = "PD", CONTROL = "CTRL", HD = "HD", HD_HD_BATCH = "HD", MSA = "ATYP",
                PSP = "ATYP", CBD = "ATYP", ATYPICAL_PD = "ATYP", GPD = "GPD"),
  GSE6613   = c("Parkinson's disease" = "PD", "healthy control" = "CTRL",
                "neurological disease control" = "NDC"),
  GSE72267  = c("Parkinson's disease" = "PD", Healthy = "CTRL"),
  GSE63061  = c(AD = "AD", CTL = "CTRL"),
  GSE63060  = c(AD = "AD", CTL = "CTRL"),
  GSE112676 = c(ALS = "ALS", CON = "CTRL", Control = "CTRL", control = "CTRL")
)

has_cohort <- function(gse) file.exists(file.path("data/processed", paste0(gse, "_genes.rds")))

fix_mixed_scale <- function(x) {
  med <- apply(x, 2, median, na.rm = TRUE)
  if (any(med < 5) && any(med > 6) && diff(range(med)) > 3) x[, med < 5] <- 2^x[, med < 5]
  x
}

expr_sex <- function(x) {
  y <- intersect(Y_GENES, rownames(x))
  if (!"XIST" %in% rownames(x) || length(y) < 2) return(rep(NA_character_, ncol(x)))
  s <- colMeans(x[y, , drop = FALSE], na.rm = TRUE) - x["XIST", ]
  out <- rep(NA_character_, length(s)); ok <- !is.na(s)
  if (sum(ok) < 4) return(out)
  km <- kmeans(s[ok], centers = c(min(s[ok]), max(s[ok])))
  out[ok] <- ifelse(km$cluster == which.max(km$centers), "M", "F")
  out
}

# Returns list(x = genes x samples, ph = phenotype with $grp and $sex_expr)
load_cohort <- function(gse) {
  obj <- readRDS(file.path("data/processed", paste0(gse, "_genes.rds")))
  x <- normalizeBetweenArrays(fix_mixed_scale(obj$expr), method = "quantile")
  ph <- obj$pheno
  stopifnot(identical(colnames(x), ph$sample_id))
  ph$sex_expr <- expr_sex(x)
  ex <- if (file.exists(EXCL_FILE)) { e <- read.csv(EXCL_FILE); e$sample_id[e$gse == gse] } else character(0)
  map <- GROUP_MAP[[gse]]
  ph$grp <- if (is.null(map)) NA else unname(map[ph$group])
  keep <- !(ph$sample_id %in% ex) & !is.na(ph$grp)
  x <- x[rowMeans(is.na(x[, keep, drop = FALSE])) <= 0.2, keep, drop = FALSE]
  list(x = x, ph = ph[keep, , drop = FALSE])
}

# Gene-wise z-score relative to reference (control) samples
zref <- function(x, ref) {
  mu <- rowMeans(x[, ref, drop = FALSE], na.rm = TRUE)
  sdv <- pmax(apply(x[, ref, drop = FALSE], 1, sd, na.rm = TRUE), 0.1)
  z <- (x - mu) / sdv
  z[is.na(z)] <- 0
  z
}

# AUC with DeLong 95% CI; direction fixed: higher score = case
auc_ci <- function(score, y, case, control) {
  sel <- y %in% c(case, control)
  if (sum(y[sel] == case) < 3 || sum(y[sel] == control) < 3) return(c(NA, NA, NA))
  r <- pROC::roc(response = y[sel], predictor = score[sel], levels = c(control, case),
                 direction = "<", quiet = TRUE)
  ci <- pROC::ci.auc(r, method = "delong")
  c(auc = as.numeric(r$auc), lo = ci[1], hi = ci[3])
}
