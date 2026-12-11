# =============================================================================
# 04_ml_and_specificity.R
# Project : Parkinson's disease blood-signature specificity vs substantia nigra
# Step 04 : minimal blood diagnostic panel (<= 10 genes) + disease-specificity test
#
# Design (no leakage):
#   * GSE99039 authors' split is respected: TRAINING (PD vs CTRL only) builds the
#     model; VALIDATION picks Elastic Net vs Random Forest; TEST is used once.
#   * Every data-dependent step (expression filter, limma pre-filter, feature
#     selection, tuning) runs inside the training data; nested CV (5-fold x 3
#     repeats) on TRAINING gives an honest internal estimate.
#   * Scaling: genes are z-scored against CONTROLS (GSE99039: training controls;
#     other cohorts: their own controls), so the panel transfers across platforms.
#   * Candidate genes are limited to genes measured in every evaluation cohort.
#
# Specificity: the locked panel is scored in PD and in non-PD neurodegeneration
#   (HD, atypical parkinsonism, neurological controls, Alzheimer's, ALS if
#   GSE112676 was processed). Similar AUCs across diseases = shared
#   neurodegeneration signal; high AUC only for PD = PD-specific signal.
#
# Run     : Rscript 04_ml_and_specificity.R     (from the project folder)
# RAM     : < 2 GB      Time: ~10-20 min (nested CV + 200 random-panel nulls)
# Outputs : results/ml/
# =============================================================================

## ---- 0. Settings ------------------------------------------------------------
set.seed(2026)
options(stringsAsFactors = FALSE)
MAX_GENES   <- 10
PREFILTER_N <- 200          # limma pre-filter inside each training fold
ALPHAS      <- c(0.2, 0.5, 0.8)
OUTER_K <- 5; OUTER_REP <- 3; INNER_K <- 5
N_NULL      <- 200          # random gene panels for the null AUC distribution
OUT <- "results/ml"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

for (p in c("glmnet", "ranger", "pROC", "ggplot2")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({ library(glmnet); library(ranger); library(pROC); library(ggplot2) })
source("R/00_utils.R")

## ---- 1. Data ----------------------------------------------------------------
EVAL <- c("GSE6613", "GSE72267", "GSE63061", "GSE63060", "GSE112676")
EVAL <- EVAL[vapply(EVAL, has_cohort, logical(1))]
message("Evaluation cohorts available: ", paste(EVAL, collapse = ", "),
        if (!"GSE112676" %in% EVAL) "  (GSE112676/ALS not processed - skipped)")

d <- load_cohort("GSE99039")
d$ph$set <- d$ph[["learning set:ch1"]]
pool <- rownames(d$x)
for (g in EVAL) pool <- intersect(pool, rownames(readRDS(file.path("data/processed", paste0(g, "_genes.rds")))$expr))
invisible(gc())

tr  <- which(d$ph$set == "TRAINING" & d$ph$grp %in% c("PD", "CTRL"))
# Expression filter on training samples only
am  <- rowMeans(d$x[pool, tr])
pool <- pool[am >= quantile(am, 0.25)]
X   <- zref(d$x[pool, ], ref = tr[d$ph$grp[tr] == "CTRL"])   # training-control reference
y   <- d$ph$grp
message(sprintf("GSE99039: %d training arrays (PD %d, CTRL %d) | candidate genes measured in all cohorts: %d",
                length(tr), sum(y[tr] == "PD"), sum(y[tr] == "CTRL"), length(pool)))

## ---- 2. Model builders (run inside training data only) ----------------------
prefilter <- function(Xtr, ytr, n = PREFILTER_N) {
  des <- model.matrix(~ factor(ytr, levels = c("CTRL", "PD")))
  fit <- eBayes(lmFit(Xtr, des))
  rownames(Xtr)[order(fit$p.value[, 2])][seq_len(min(n, nrow(Xtr)))]
}

fit_en <- function(Xtr, ytr) {
  feats <- prefilter(Xtr, ytr)
  xm <- t(Xtr[feats, ]); yy <- as.integer(ytr == "PD")
  foldid <- sample(rep(seq_len(INNER_K), length.out = length(yy)))
  best <- NULL
  for (a in ALPHAS) {
    cv <- cv.glmnet(xm, yy, family = "binomial", alpha = a, foldid = foldid, type.measure = "auc")
    ok <- which(cv$nzero <= MAX_GENES & cv$nzero >= 1)
    if (!length(ok)) next
    i <- ok[which.max(cv$cvm[ok])]
    if (is.null(best) || cv$cvm[i] > best$auc) best <- list(auc = cv$cvm[i], alpha = a, lambda = cv$lambda[i], fit = cv$glmnet.fit)
  }
  if (is.null(best)) stop("Elastic net found no model with 1-", MAX_GENES, " genes")
  b <- as.matrix(coef(best$fit, s = best$lambda))
  b <- b[b[, 1] != 0, , drop = FALSE]
  list(type = "EN", genes = setdiff(rownames(b), "(Intercept)"), beta = b, alpha = best$alpha,
       lambda = best$lambda, inner_auc = best$auc)
}
predict_en <- function(m, Xnew) {
  b <- m$beta; g <- setdiff(rownames(b), "(Intercept)")
  as.numeric(b["(Intercept)", 1] + crossprod(Xnew[g, , drop = FALSE], b[g, 1]))
}

safe <- function(g) make.names(g, unique = TRUE)
fit_rf <- function(Xtr, ytr) {
  feats <- prefilter(Xtr, ytr)
  df <- as.data.frame(t(Xtr[feats, ])); names(df) <- safe(feats)
  rf1 <- ranger(x = df, y = factor(ytr, levels = c("CTRL", "PD")), num.trees = 500,
                importance = "permutation", seed = 2026)
  imp <- sort(rf1$variable.importance, decreasing = TRUE)
  top <- feats[match(names(imp)[seq_len(min(MAX_GENES, length(imp)))], safe(feats))]
  df2 <- as.data.frame(t(Xtr[top, , drop = FALSE])); names(df2) <- safe(top)
  rf2 <- ranger(x = df2, y = factor(ytr, levels = c("CTRL", "PD")), num.trees = 1000,
                probability = TRUE, seed = 2026)
  list(type = "RF", genes = top, importance = imp[seq_along(top)], fit = rf2)
}
predict_rf <- function(m, Xnew) {
  df <- as.data.frame(t(Xnew[m$genes, , drop = FALSE])); names(df) <- safe(m$genes)
  predict(m$fit, data = df)$predictions[, "PD"]
}
builders <- list(EN = list(fit = fit_en, pred = predict_en), RF = list(fit = fit_rf, pred = predict_rf))

## ---- 3. Nested CV on TRAINING -----------------------------------------------
message("\n[nested CV] ", OUTER_K, "-fold x ", OUTER_REP, " repeats on TRAINING...")
cv_rows <- list(); sel <- list(EN = character(0), RF = character(0))
for (r in seq_len(OUTER_REP)) {
  folds <- integer(length(tr))
  for (cl in c("PD", "CTRL")) { idx <- which(y[tr] == cl); folds[idx] <- sample(rep(seq_len(OUTER_K), length.out = length(idx))) }
  for (k in seq_len(OUTER_K)) {
    itr <- tr[folds != k]; ite <- tr[folds == k]
    Xk <- zref(d$x[pool, ], ref = itr[y[itr] == "CTRL"])    # reference re-estimated inside the fold
    for (mname in names(builders)) {
      m <- builders[[mname]]$fit(Xk[, itr], y[itr])
      sel[[mname]] <- c(sel[[mname]], m$genes)
      cv_rows[[length(cv_rows) + 1]] <- data.frame(model = mname, rep = r, fold = k,
        sample_id = d$ph$sample_id[ite], y = y[ite], score = builders[[mname]]$pred(m, Xk[, ite]))
    }
  }
  message("  repeat ", r, " done")
}
cvp <- do.call(rbind, cv_rows)
write.csv(cvp, file.path(OUT, "nestedcv_predictions.csv"), row.names = FALSE)
nested_auc <- do.call(rbind, lapply(split(cvp, list(cvp$model, cvp$rep)), function(s)
  data.frame(model = s$model[1], rep = s$rep[1], t(auc_ci(s$score, s$y, "PD", "CTRL")))))
freq <- do.call(rbind, lapply(names(sel), function(mn) {
  tb <- sort(table(sel[[mn]]), decreasing = TRUE)
  data.frame(model = mn, gene = names(tb), times_selected = as.integer(tb),
             pct_of_fits = round(100 * as.integer(tb) / (OUTER_K * OUTER_REP), 1))
}))
write.csv(freq, file.path(OUT, "nestedcv_selection_frequency.csv"), row.names = FALSE)
message("Nested-CV AUC (mean over repeats): ",
        paste(sprintf("%s %.3f", unique(nested_auc$model), tapply(nested_auc$auc, nested_auc$model, mean)), collapse = " | "))

## ---- 4. Final panels on full TRAINING; VALIDATION chooses; TEST once ---------
final <- lapply(builders, function(b) b$fit(X[, tr], y[tr]))
saveRDS(final, file.path(OUT, "final_models.rds"))
write.csv(data.frame(gene = rownames(final$EN$beta), coefficient = final$EN$beta[, 1]),
          file.path(OUT, "panel_EN.csv"), row.names = FALSE)
write.csv(data.frame(gene = final$RF$genes, importance = unname(final$RF$importance)),
          file.path(OUT, "panel_RF.csv"), row.names = FALSE)
message("\nEN panel (", length(final$EN$genes), " genes, alpha ", final$EN$alpha, "): ", paste(final$EN$genes, collapse = ", "))
message("RF panel (", length(final$RF$genes), " genes): ", paste(final$RF$genes, collapse = ", "))

score99 <- sapply(names(builders), function(mn) builders[[mn]]$pred(final[[mn]], X))
va <- d$ph$set == "VALIDATION"; te <- d$ph$set == "TEST"
val_auc <- sapply(names(builders), function(mn) unname(auc_ci(score99[va, mn], y[va], "PD", "CTRL")[1]))
LOCKED <- names(which.max(val_auc))
message(sprintf("VALIDATION AUC: EN %.3f | RF %.3f  ->  locked model: %s", val_auc["EN"], val_auc["RF"], LOCKED))
writeLines(LOCKED, file.path(OUT, "locked_model.txt"))

## ---- 5. Evaluate both models everywhere (locked model flagged) ---------------
rows <- list(); scores_out <- list()
add <- function(model, cohort, contrast, s, yy, case, ctrl, note = "") {
  a <- auc_ci(s, yy, case, ctrl)
  rows[[length(rows) + 1]] <<- data.frame(model = model, locked = model == LOCKED, cohort = cohort,
    contrast = contrast, n_case = sum(yy == case), n_control = sum(yy == ctrl),
    AUC = a[1], CI_low = a[2], CI_high = a[3], note = note)
}
for (mn in names(builders)) {
  add(mn, "GSE99039", "PD vs CTRL", score99[va, mn], y[va], "PD", "CTRL", "VALIDATION")
  add(mn, "GSE99039", "PD vs CTRL", score99[te, mn], y[te], "PD", "CTRL", "TEST (used once)")
  vt <- va | te                                       # never-trained samples only
  for (cc in list(c("HD", "CTRL"), c("ATYP", "CTRL"), c("GPD", "CTRL"), c("PD", "HD"), c("PD", "ATYP")))
    add(mn, "GSE99039", paste(cc[1], "vs", cc[2]), score99[vt, mn], y[vt], cc[1], cc[2], "VALIDATION+TEST")
}
scores_out$GSE99039 <- data.frame(cohort = "GSE99039", sample_id = d$ph$sample_id, grp = y, set = d$ph$set, score99)

ext_contrasts <- list(GSE6613 = list(c("PD", "CTRL"), c("NDC", "CTRL"), c("PD", "NDC")),
                      GSE72267 = list(c("PD", "CTRL")), GSE63061 = list(c("AD", "CTRL")),
                      GSE63060 = list(c("AD", "CTRL")), GSE112676 = list(c("ALS", "CTRL")))
for (g in EVAL) {
  e <- load_cohort(g)
  xe <- matrix(NA_real_, length(pool), ncol(e$x), dimnames = list(pool, colnames(e$x)))
  hit <- intersect(pool, rownames(e$x)); xe[hit, ] <- e$x[hit, ]
  if (length(hit) < length(pool)) message("  [", g, "] ", length(pool) - length(hit), " pool genes filtered out (set to 0 after z-scoring)")
  Xe <- zref(xe, ref = which(e$ph$grp == "CTRL"))
  se <- sapply(names(builders), function(mn) builders[[mn]]$pred(final[[mn]], Xe))
  for (mn in names(builders)) for (cc in ext_contrasts[[g]])
    add(mn, g, paste(cc[1], "vs", cc[2]), se[, mn], e$ph$grp, cc[1], cc[2], "external")
  scores_out[[g]] <- data.frame(cohort = g, sample_id = e$ph$sample_id, grp = e$ph$grp, set = "external", se)
  rm(e, xe, Xe); invisible(gc())
}
auc_tab <- do.call(rbind, rows)
write.csv(auc_tab, file.path(OUT, "auc_table.csv"), row.names = FALSE)
write.csv(do.call(rbind, scores_out), file.path(OUT, "panel_scores_all_samples.csv"), row.names = FALSE)

## ---- 6. Null: random gene panels of the same size (TEST AUC) ----------------
k <- length(final[[LOCKED]]$genes)
null_auc <- replicate(N_NULL, {
  gs <- sample(pool, k)
  df <- data.frame(y = as.integer(y[tr] == "PD"), t(X[gs, tr])); names(df)[-1] <- safe(gs)
  fit <- suppressWarnings(glm(y ~ ., data = df, family = binomial))
  nd <- as.data.frame(t(X[gs, te])); names(nd) <- safe(gs)
  auc_ci(predict(fit, nd), y[te], "PD", "CTRL")[1]
})
obs <- auc_tab$AUC[auc_tab$model == LOCKED & auc_tab$note == "TEST (used once)"]
null_sum <- data.frame(locked_model = LOCKED, panel_size = k, test_AUC = obs,
                       null_mean = mean(null_auc, na.rm = TRUE), null_95pct = quantile(null_auc, 0.95, na.rm = TRUE),
                       empirical_p = (1 + sum(null_auc >= obs, na.rm = TRUE)) / (1 + sum(!is.na(null_auc))))
write.csv(null_sum, file.path(OUT, "random_panel_null.csv"), row.names = FALSE)

## ---- 7. Interpretation helper -----------------------------------------------
L <- subset(auc_tab, locked)
pd_ext <- L$AUC[L$contrast == "PD vs CTRL"]
other  <- L$AUC[L$contrast %in% c("HD vs CTRL", "ATYP vs CTRL", "AD vs CTRL", "ALS vs CTRL", "NDC vs CTRL")]
verdict <- if (mean(pd_ext, na.rm = TRUE) < 0.6) {
  "PD vs control discrimination is weak (mean AUC < 0.60): no usable PD blood panel in these data."
} else if (mean(other, na.rm = TRUE) >= mean(pd_ext, na.rm = TRUE) - 0.05) {
  "The panel separates other neurodegenerative diseases from controls about as well as PD: shared (pan-neurodegenerative) blood signal, not PD-specific."
} else "The panel separates PD from controls better than other diseases: evidence of PD-specific signal."
writeLines(c(sprintf("Locked model: %s (%d genes)", LOCKED, k),
             sprintf("Mean AUC PD vs CTRL (validation, test, external): %.3f", mean(pd_ext, na.rm = TRUE)),
             sprintf("Mean AUC other disease vs CTRL: %.3f", mean(other, na.rm = TRUE)),
             sprintf("Random %d-gene panels: test AUC mean %.3f; panel empirical p = %.3f", k, null_sum$null_mean, null_sum$empirical_p),
             paste("Reading:", verdict)), file.path(OUT, "interpretation.txt"))

## ---- 8. Figures (300 dpi) ---------------------------------------------------
pf <- L; pf$label <- paste0(pf$cohort, " ", pf$contrast, if (nrow(pf)) ifelse(pf$note == "external", "", paste0(" (", pf$note, ")")))
pf$type <- ifelse(grepl("^PD vs CTRL", pf$contrast), "PD vs control",
           ifelse(grepl("^PD vs", pf$contrast), "PD vs other disease", "other disease vs control"))
pf$label <- factor(pf$label, levels = pf$label[order(pf$type, pf$AUC)])
p1 <- ggplot(pf, aes(AUC, label, colour = type)) +
  geom_vline(xintercept = 0.5, linetype = 2, colour = "grey50") +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.25) + geom_point(size = 2) +
  scale_colour_manual(values = c("PD vs control" = "#B2182B", "other disease vs control" = "#2166AC",
                                 "PD vs other disease" = "#7F7F7F")) +
  coord_cartesian(xlim = c(0.3, 1)) +
  labs(title = sprintf("Locked %s panel (%d genes): AUC with DeLong 95%% CI", LOCKED, k),
       x = "AUC", y = NULL, colour = NULL) + theme_bw(base_size = 9) + theme(legend.position = "bottom")
ggsave(file.path(OUT, "specificity_forest.png"), p1, width = 7, height = 5, dpi = 300)

sc <- do.call(rbind, scores_out)
curves <- list(
  "PD vs CTRL (GSE99039 test)" = list(s = sc[sc$cohort == "GSE99039" & sc$set == "TEST", ], case = "PD"),
  "HD vs CTRL (GSE99039 val+test)" = list(s = sc[sc$cohort == "GSE99039" & sc$set %in% c("VALIDATION", "TEST"), ], case = "HD"),
  "ATYP vs CTRL (GSE99039 val+test)" = list(s = sc[sc$cohort == "GSE99039" & sc$set %in% c("VALIDATION", "TEST"), ], case = "ATYP"),
  "PD vs CTRL (GSE6613)" = list(s = sc[sc$cohort == "GSE6613", ], case = "PD"),
  "PD vs CTRL (GSE72267, drug-naive)" = list(s = sc[sc$cohort == "GSE72267", ], case = "PD"),
  "AD vs CTRL (GSE63061)" = list(s = sc[sc$cohort == "GSE63061", ], case = "AD"),
  "ALS vs CTRL (GSE112676)" = list(s = sc[sc$cohort == "GSE112676", ], case = "ALS"))
roc_df <- do.call(rbind, lapply(names(curves), function(nm) {
  s <- curves[[nm]]$s; if (is.null(s) || !nrow(s)) return(NULL)
  s <- s[s$grp %in% c(curves[[nm]]$case, "CTRL"), ]
  if (sum(s$grp == "CTRL") < 3 || sum(s$grp != "CTRL") < 3) return(NULL)
  r <- roc(s$grp, s[[LOCKED]], levels = c("CTRL", curves[[nm]]$case), direction = "<", quiet = TRUE)
  data.frame(curve = sprintf("%s, AUC %.2f", nm, auc(r)), fpr = 1 - r$specificities, tpr = r$sensitivities)
}))
p2 <- ggplot(roc_df, aes(fpr, tpr, colour = curve)) + geom_abline(linetype = 2, colour = "grey60") +
  geom_step(linewidth = 0.6) + coord_equal() +
  labs(title = paste("ROC curves of the locked", LOCKED, "panel"), x = "1 - specificity",
       y = "Sensitivity", colour = NULL) + theme_bw(base_size = 9) + theme(legend.position = "right")
ggsave(file.path(OUT, "roc_multidisease.png"), p2, width = 8.5, height = 5, dpi = 300)

writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_04.txt"))
message("\n", paste(readLines(file.path(OUT, "interpretation.txt")), collapse = "\n"))
print(L[, c("cohort", "contrast", "note", "n_case", "n_control", "AUC", "CI_low", "CI_high")], row.names = FALSE)
