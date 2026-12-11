# =============================================================================
# 01b_compare_with_python_qc.R
# Checks that Script 01's GSE99039 QC (R) flags the same samples as the
# independent Python check (results/qc/GSE99039_*_python.csv).
# Run from the project folder after: Rscript 01_download_and_qc.R GSE99039
# =============================================================================
r_ph  <- read.csv("data/processed/GSE99039_pheno.csv", check.names = FALSE)
py_sx <- read.csv("results/qc/GSE99039_sexcheck_python.csv", check.names = FALSE)
py_ao <- read.csv("results/qc/GSE99039_array_outliers_python.csv", check.names = FALSE)
names(py_sx)[1] <- "sample_id"; names(py_ao)[1] <- "sample_id"
# Python writes True/False; R writes TRUE/FALSE: read both as logical
as_lgl <- function(v) toupper(trimws(as.character(v))) == "TRUE"
for (cc in c("mismatch", "ambiguous")) py_sx[[cc]] <- as_lgl(py_sx[[cc]])
for (cc in c("sex_mismatch", "sex_ambiguous", "array_outlier")) r_ph[[cc]] <- as_lgl(r_ph[[cc]])

compare <- function(label, r_ids, py_ids) {
  r_ids <- sort(unique(r_ids)); py_ids <- sort(unique(py_ids))
  same <- identical(r_ids, py_ids)
  cat(sprintf("\n%-16s R: %2d | Python: %2d | %s\n", label, length(r_ids), length(py_ids),
              if (same) "IDENTICAL" else "DIFFERENT"))
  if (!same) {
    only_r  <- setdiff(r_ids, py_ids); only_py <- setdiff(py_ids, r_ids)
    if (length(only_r))  cat("  only in R:     ", paste(only_r,  collapse = ", "), "\n")
    if (length(only_py)) cat("  only in Python:", paste(only_py, collapse = ", "), "\n")
  }
  same
}

cat("Samples: R =", nrow(r_ph), "| Python =", nrow(py_sx), "\n")
ok <- c(
  compare("Sex mismatches",  r_ph$sample_id[r_ph$sex_mismatch %in% TRUE],  py_sx$sample_id[py_sx$mismatch %in% TRUE]),
  compare("Sex ambiguous",   r_ph$sample_id[r_ph$sex_ambiguous %in% TRUE], py_sx$sample_id[py_sx$ambiguous %in% TRUE]),
  compare("Array outliers",  r_ph$sample_id[r_ph$array_outlier %in% TRUE], py_ao$sample_id)
)
# Predicted sex, sample by sample
m <- merge(r_ph[, c("sample_id", "sex_pred")], py_sx[, c("sample_id", "sex_pred")],
           by = "sample_id", suffixes = c("_R", "_py"))
n_diff <- sum(m$sex_pred_R != m$sex_pred_py, na.rm = TRUE)
cat(sprintf("\nPredicted sex differs for %d of %d samples\n", n_diff, nrow(m)))
if (n_diff) print(m[which(m$sex_pred_R != m$sex_pred_py), ])

# Array outliers are computed on genes in R but on probes in Python, so they
# need not agree exactly; the verdict rests on the sex check.
cat("\nNote: array outliers use genes in R but probes in Python, so small differences are expected.\n")
cat(if (all(ok[1:2]) && n_diff == 0) "\nVERDICT: R and Python QC agree. Safe to run the other 9 cohorts.\n"
    else "\nVERDICT: differences above. Small ones on borderline (ambiguous) samples are expected from k-means; send me this output before going on.\n")
