# =============================================================================
# 01_download_and_qc.R
# Project : Parkinson's disease blood-signature specificity vs substantia nigra
# Step 01 : Download processed GEO series matrices ONE AT A TIME, collapse
#           probes to genes, verify sample counts, run array QC and the
#           sex check (XIST vs Y-chromosome genes).
#
# RAM     : designed for an 8 GB laptop. Only one cohort is held in memory;
#           every object is removed and gc() is called before the next one.
#           Largest cohort (GSE99039, 54,675 probes x 558 arrays) is ~250 MB.
# Re-run  : safe. A cohort whose processed .rds already exists is skipped
#           (set FORCE <- TRUE to redo everything).
#
# Outputs : data/raw/<GSE>/                 downloaded series matrices
#           data/processed/<GSE>_genes.rds  list(expr, pheno, meta)
#           data/processed/<GSE>_pheno.csv  phenotype + QC flags
#           results/qc/<GSE>_sexcheck.png   XIST vs Y-gene plot (300 dpi)
#           results/qc/qc_summary.csv       one row per cohort
#           results/qc/sessionInfo_01.txt
# =============================================================================

## ---- 0. Settings ------------------------------------------------------------
FORCE    <- FALSE        # TRUE = re-download and re-process every cohort
# Which cohorts to run: GSE IDs given on the command line
# (Rscript 01_download_and_qc.R GSE99039), else all of them.
# Cohorts already processed are skipped, so a later full run won't redo them.
.args   <- commandArgs(trailingOnly = TRUE)
RUN_ONLY <- if (length(.args)) toupper(.args) else NULL

options(timeout = 3600)  # allow up to 1 h per download on slow connections
options(stringsAsFactors = FALSE)
set.seed(2026)

## ---- 1. Packages (install once) --------------------------------------------
cran_pkgs <- c("ggplot2")
bioc_pkgs <- c("GEOquery", "Biobase", "AnnotationDbi",
               "hgu133plus2.db",      # GPL570  (HG-U133 Plus 2.0)
               "hgu133a.db",          # GPL96   (HG-U133A)
               "hgu133a2.db",         # GPL571  (HG-U133A 2.0)
               "illuminaHumanv3.db",  # GPL6947 (HumanHT-12 V3)
               "illuminaHumanv4.db")  # GPL10558 (HumanHT-12 V4)

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
miss_cran <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss_cran)) install.packages(miss_cran)
miss_bioc <- bioc_pkgs[!vapply(bioc_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss_bioc)) BiocManager::install(miss_bioc, update = FALSE, ask = FALSE)

suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
  library(AnnotationDbi)
  library(ggplot2)
})

dir.create("data/raw",       recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results/qc",     recursive = TRUE, showWarnings = FALSE)

## ---- 2. Cohort table (counts verified on GEO, 11 Dec 2026) ------------------
cohorts <- data.frame(
  gse = c("GSE99039", "GSE6613", "GSE72267",
          "GSE49036", "GSE20292", "GSE20141", "GSE7621",
          "GSE63060", "GSE63061", "GSE112676"),
  role = c("blood_PD_discovery", "blood_PD_replication", "blood_PD_drugnaive",
           "brain_SN_braak", "brain_SN_whole", "brain_SNpc_neurons", "brain_SN_check",
           "blood_AD_batch1", "blood_AD_batch2", "blood_ALS"),
  gpl = c("GPL570", "GPL96", "GPL571",
          "GPL570", "GPL96", "GPL570", "GPL570",
          "GPL6947", "GPL10558", "GPL6947"),
  n_expected = c(558, 105, 59, 28, 29, 18, 25, 329, 388, 741),
  # characteristic tag holding the diagnosis ("" = untagged values on GEO)
  group_tag = c("disease label", "", "diagnosis",
                "disease state", "disease state", "disease state", "",
                "status", "status", "diagnosis")
)

# Key group counts seen on GEO; printed against what the matrix contains.
expected_groups <- list(
  GSE99039  = c(CONTROL = 233, IPD = 205, GPD = 41, HD = 19, HD_HD_BATCH = 8,
                MSA = 8, PSP = 8, CBD = 2, ATYPICAL_PD = 3),
  GSE6613   = c("Parkinson's disease" = 50, "healthy control" = 22,
                "neurological disease control" = 33),
  GSE72267  = c("Parkinson's disease" = 40, Healthy = 19),
  GSE49036  = c(control = 8, "incidental Lewy body disease" = 5, "Parkinson's disease" = 15),
  GSE20292  = c(Control = 18, "Parkinsons disease" = 11),
  GSE20141  = c(control = 8, "Parkinson's disease" = 10),
  GSE7621   = c("Old Control" = 9, "Parkinson's Disease" = 16),
  GSE63060  = c(AD = 145, MCI = 80, CTL = 104),
  GSE63061  = c(AD = 139, MCI = 109, CTL = 134),
  GSE112676 = c(ALS = 233, CON = 508)
)

annot_pkg <- c(GPL570 = "hgu133plus2.db", GPL96 = "hgu133a.db", GPL571 = "hgu133a2.db",
               GPL6947 = "illuminaHumanv3.db", GPL10558 = "illuminaHumanv4.db")

Y_GENES <- c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y")

## ---- 3. Helper functions ----------------------------------------------------

# Map any sex label to "F" / "M" / NA ("Sex: m", "female", "M" ...)
norm_sex <- function(v) {
  v <- tolower(trimws(sub("^[^:]*:\\s*", "", as.character(v))))
  out <- rep(NA_character_, length(v))
  out[v %in% c("f", "female", "woman")] <- "F"
  out[v %in% c("m", "male", "man")]     <- "M"
  out
}

# Recorded sex: tagged column first ("Sex:ch1", "gender:ch1"),
# then untagged characteristics (GSE7621 stores "female"/"male" untagged).
find_sex <- function(pd) {
  tagged <- grep("^(sex|gender)(:ch1)?$", names(pd), ignore.case = TRUE, value = TRUE)
  if (length(tagged)) return(norm_sex(pd[[tagged[1]]]))
  charcols <- grep("^characteristics_ch1", names(pd), value = TRUE)
  if (!length(charcols)) return(rep(NA_character_, nrow(pd)))
  s <- lapply(charcols, function(cc) {
    v <- as.character(pd[[cc]])
    ifelse(grepl(":", v), NA_character_, norm_sex(v))   # untagged only
  })
  Reduce(function(a, b) ifelse(is.na(a), b, a), s)
}

# Diagnosis group: tagged column if given, else the first untagged,
# non-sex characteristic value per sample (GSE6613, GSE7621).
find_group <- function(pd, group_tag) {
  if (nzchar(group_tag)) {
    col <- paste0(group_tag, ":ch1")
    if (col %in% names(pd)) return(trimws(as.character(pd[[col]])))
    warning("Column '", col, "' not found; falling back to untagged values")
  }
  charcols <- grep("^characteristics_ch1", names(pd), value = TRUE)
  vals <- sapply(charcols, function(cc) trimws(as.character(pd[[cc]])))
  if (is.null(dim(vals))) vals <- matrix(vals, nrow = nrow(pd))
  apply(vals, 1, function(r) {
    r <- r[!grepl(":", r) & is.na(norm_sex(r)) & nzchar(r)]
    if (length(r)) r[1] else NA_character_
  })
}

# GEO2R rule: log2-transform only if values look unlogged
needs_log2 <- function(x) {
  qx <- as.numeric(quantile(x, c(0, 0.25, 0.5, 0.75, 0.99, 1), na.rm = TRUE))
  (qx[5] > 100) || (qx[6] - qx[1] > 50 && qx[2] > 0)
}

# Probe -> gene symbol; keep the probe with the highest mean per gene
collapse_to_genes <- function(x, gpl) {
  pkg <- annot_pkg[[gpl]]
  db  <- getExportedValue(pkg, pkg)
  sym <- suppressMessages(AnnotationDbi::mapIds(
    db, keys = rownames(x), column = "SYMBOL",
    keytype = "PROBEID", multiVals = "first"))
  map_rate <- mean(!is.na(sym))
  if (map_rate < 0.3)
    stop(sprintf("Only %.0f%% of probes mapped with %s: check probe IDs", 100 * map_rate, pkg))
  keep <- !is.na(sym)
  x <- x[keep, , drop = FALSE]; sym <- sym[keep]
  ord <- order(sym, -rowMeans(x, na.rm = TRUE))
  x <- x[ord, , drop = FALSE]; sym <- sym[ord]
  first <- !duplicated(sym)
  x <- x[first, , drop = FALSE]
  rownames(x) <- sym[first]
  attr(x, "map_rate") <- map_rate
  x
}

# Sex check: 2-cluster k-means on (XIST, mean Y genes);
# flags mismatches with recorded sex and ambiguous samples.
sex_check <- function(xg, sex_recorded) {
  n <- ncol(xg)
  res <- data.frame(xist = NA_real_, ymean = NA_real_, sex_pred = NA_character_,
                    sex_ambiguous = NA, sex_mismatch = NA)[rep(1, n), ]
  y_present <- intersect(Y_GENES, rownames(xg))
  if (!"XIST" %in% rownames(xg) || length(y_present) < 2) {
    warning("XIST or Y genes missing: sex check skipped"); return(res)
  }
  res$xist  <- as.numeric(xg["XIST", ])
  res$ymean <- colMeans(xg[y_present, , drop = FALSE], na.rm = TRUE)
  X  <- cbind(res$xist, res$ymean)
  ok <- complete.cases(X)
  if (sum(ok) < 6) { warning("Too few samples for sex clustering"); return(res) }

  km <- kmeans(X[ok, ], centers = 2, nstart = 25)
  male_cl <- which.max(km$centers[, 2])                  # higher Y = male
  sep_y    <- km$centers[male_cl, 2] - km$centers[3 - male_cl, 2]
  sep_xist <- km$centers[3 - male_cl, 1] - km$centers[male_cl, 1]
  if (sep_y < 1 || sep_xist < 1) {
    warning(sprintf("Clusters not separated (dY=%.2f, dXIST=%.2f): single-sex cohort or weak probes",
                    sep_y, sep_xist))
    return(res)
  }
  cl <- km$cluster
  d  <- sapply(1:2, function(k) sqrt(rowSums(sweep(X[ok, ], 2, km$centers[k, ])^2)))
  own   <- d[cbind(seq_along(cl), cl)]
  other <- d[cbind(seq_along(cl), 3 - cl)]

  res$sex_pred[ok]      <- ifelse(cl == male_cl, "M", "F")
  res$sex_ambiguous[ok] <- (own / other) > 0.7          # close to both centres
  res$sex_mismatch      <- !is.na(sex_recorded) & !is.na(res$sex_pred) &
                           sex_recorded != res$sex_pred
  res
}

# Array-level outliers: robust z of per-sample median and IQR
array_outliers <- function(x) {
  med <- apply(x, 2, median, na.rm = TRUE)
  iqr <- apply(x, 2, IQR,    na.rm = TRUE)
  rz  <- function(v) (v - median(v)) / (mad(v) + 1e-9)
  data.frame(array_median = med, array_iqr = iqr,
             array_outlier = abs(rz(med)) > 3 | abs(rz(iqr)) > 3)
}

mem_mb <- function() round(sum(gc()[, 2]), 0)

## ---- 4. Process one cohort --------------------------------------------------
process_cohort <- function(row) {
  gse <- row$gse; gpl <- row$gpl
  out_rds <- file.path("data/processed", paste0(gse, "_genes.rds"))
  if (file.exists(out_rds) && !FORCE) {
    message("[", gse, "] already processed - skipping (set FORCE <- TRUE to redo)")
    return(readRDS(out_rds)$meta$summary)
  }
  message("\n==== [", gse, "] ", row$role, " | ", gpl, " ====")

  raw_dir <- file.path("data/raw", gse)
  dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
  # Use an already-downloaded series matrix if present (works offline),
  # otherwise download it from GEO.
  local_mx <- list.files(raw_dir, pattern = "_series_matrix\\.txt\\.gz$", full.names = TRUE)
  if (length(local_mx)) {
    message("  using local file(s): ", paste(basename(local_mx), collapse = ", "))
    gl <- lapply(local_mx, function(f) getGEO(filename = f, getGPL = FALSE))
  } else {
    gl <- getGEO(gse, GSEMatrix = TRUE, getGPL = FALSE, destdir = raw_dir)
  }
  idx <- which(vapply(gl, annotation, character(1)) == gpl)
  if (!length(idx)) stop("Platform ", gpl, " not found in ", gse)
  eset <- gl[[idx[1]]]
  rm(gl); invisible(gc())

  x  <- exprs(eset)
  pd <- pData(eset)
  rm(eset); invisible(gc())
  if (nrow(x) == 0) stop("Series matrix has no expression values")

  # Sample count check
  n_found <- ncol(x)
  message(sprintf("  samples: found %d | expected %d -> %s",
                  n_found, row$n_expected,
                  ifelse(n_found == row$n_expected, "OK", "MISMATCH")))

  # Scale check / log2
  logged <- needs_log2(x)
  if (logged) { x[x <= 0] <- NA; x <- log2(x); message("  log2 applied") }

  # Probe -> gene
  xg <- collapse_to_genes(x, gpl)
  map_rate <- attr(xg, "map_rate")
  rm(x); invisible(gc())
  message(sprintf("  genes: %d (%.0f%% probes mapped) | RAM in use ~%d MB",
                  nrow(xg), 100 * map_rate, mem_mb()))

  # Phenotypes
  group        <- find_group(pd, row$group_tag)
  sex_recorded <- find_sex(pd)
  tab <- table(group, useNA = "ifany")
  message("  groups: ", paste(names(tab), tab, sep = "=", collapse = " | "))
  exp_g <- expected_groups[[gse]]
  if (!is.null(exp_g)) {
    got <- as.integer(tab[names(exp_g)]); got[is.na(got)] <- 0L
    bad <- names(exp_g)[got != exp_g]
    message("  expected group counts: ",
            if (length(bad)) paste("MISMATCH in", paste(bad, collapse = ", ")) else "OK")
  }

  # QC
  sc <- sex_check(xg, sex_recorded)
  ao <- array_outliers(xg)

  ch1_cols <- grep(":ch1$", names(pd), value = TRUE)
  pheno <- data.frame(sample_id = colnames(xg),
                      title = pd$title,
                      group = group,
                      sex_recorded = sex_recorded,
                      sc, ao,
                      pd[, ch1_cols, drop = FALSE],
                      check.names = FALSE, row.names = NULL)
  stopifnot(identical(pheno$sample_id, rownames(pd)))

  # Sex-check plot
  if (!all(is.na(pheno$xist))) {
    pheno$status <- ifelse(pheno$sex_mismatch %in% TRUE, "mismatch",
                    ifelse(pheno$sex_ambiguous %in% TRUE, "ambiguous", "consistent"))
    p <- ggplot(pheno, aes(xist, ymean,
                           colour = ifelse(is.na(sex_recorded), "not recorded", sex_recorded),
                           shape = status)) +
      geom_point(size = 2, alpha = 0.8) +
      scale_shape_manual(values = c(consistent = 16, ambiguous = 1, mismatch = 4)) +
      labs(title = paste(gse, "- sex check"),
           subtitle = sprintf("%d mismatches, %d ambiguous, n = %d",
                              sum(pheno$sex_mismatch, na.rm = TRUE),
                              sum(pheno$sex_ambiguous, na.rm = TRUE), nrow(pheno)),
           x = "XIST (log2)", y = "Mean Y genes (log2)",
           colour = "Recorded sex", shape = "Call") +
      theme_bw(base_size = 11)
    ggsave(file.path("results/qc", paste0(gse, "_sexcheck.png")),
           p, width = 6, height = 4.5, dpi = 300)
    pheno$status <- NULL
  }

  summary_row <- data.frame(
    gse = gse, role = row$role, gpl = gpl,
    n_expected = row$n_expected, n_found = n_found,
    n_ok = n_found == row$n_expected,
    n_genes = nrow(xg), probe_map_rate = round(map_rate, 3),
    log2_applied = logged,
    sex_recorded_n = sum(!is.na(sex_recorded)),
    sex_mismatch_n = sum(pheno$sex_mismatch, na.rm = TRUE),
    sex_ambiguous_n = sum(pheno$sex_ambiguous, na.rm = TRUE),
    array_outlier_n = sum(pheno$array_outlier, na.rm = TRUE)
  )
  message(sprintf("  sex: %d recorded | %d mismatches | %d ambiguous | array outliers: %d",
                  summary_row$sex_recorded_n, summary_row$sex_mismatch_n,
                  summary_row$sex_ambiguous_n, summary_row$array_outlier_n))

  saveRDS(list(expr = xg, pheno = pheno,
               meta = list(gse = gse, gpl = gpl, role = row$role,
                           log2_applied = logged, date = Sys.Date(),
                           summary = summary_row)),
          out_rds)
  write.csv(pheno, file.path("data/processed", paste0(gse, "_pheno.csv")), row.names = FALSE)

  rm(xg, pd, pheno, sc, ao); invisible(gc())
  summary_row
}

## ---- 5. Run sequentially ----------------------------------------------------
todo <- if (is.null(RUN_ONLY)) cohorts else cohorts[cohorts$gse %in% RUN_ONLY, ]
summaries <- list()
for (i in seq_len(nrow(todo))) {
  res <- tryCatch(process_cohort(todo[i, ]),
                  error = function(e) {
                    message("  !! [", todo$gse[i], "] FAILED: ", conditionMessage(e))
                    data.frame(gse = todo$gse[i], role = todo$role[i], gpl = todo$gpl[i],
                               n_expected = todo$n_expected[i], n_found = NA, n_ok = FALSE,
                               n_genes = NA, probe_map_rate = NA, log2_applied = NA,
                               sex_recorded_n = NA, sex_mismatch_n = NA,
                               sex_ambiguous_n = NA, array_outlier_n = NA)
                  })
  summaries[[i]] <- res
  invisible(gc())
}

qc_summary <- do.call(rbind, summaries)
write.csv(qc_summary, "results/qc/qc_summary.csv", row.names = FALSE)
print(qc_summary)

writeLines(capture.output(sessionInfo()), "results/qc/sessionInfo_01.txt")
message("\nDone. Review results/qc/qc_summary.csv and the *_sexcheck.png plots.\n",
        "Decide exclusions (sex mismatches, array outliers) before Script 02.")
