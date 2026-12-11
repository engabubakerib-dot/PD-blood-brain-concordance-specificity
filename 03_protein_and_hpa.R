pI <- hydrophobicity <- instaIndex <- aIndex <- function(seq, ...) rep(NA_real_, length(seq))
# =============================================================================
# 03_protein_and_hpa.R
# Project : Parkinson's disease blood-signature specificity vs substantia nigra
# Step 03 : gene -> protein translation of the blood-brain candidates
#           (1) candidate sets from Script 02
#           (2) UniProt (reviewed, human): accession, length, mass, location,
#               signal peptide, transmembrane, physicochemical properties
#           (3) STRING: PPI network (medium 0.4 and high 0.7 confidence),
#               PPI-enrichment test, hub genes (degree, betweenness, MCC),
#               functional enrichment against the tested-gene background
#           (4) Human Protein Atlas: secretome location, measured plasma
#               concentration (immunoassay / mass spectrometry), blood-cell
#               and brain specificity
#           (5) ranked candidate table
#
# Input   : results/concordance/genes_blood_vs_SN.csv,
#           results/meta/meta_blood.csv, results/meta/meta_SN_plus7621.csv
# Network : UniProt, STRING and HPA web services (responses are cached in
#           results/protein/raw/, so a re-run works offline)
# RAM     : < 1 GB
# Run     : Rscript 03_protein_and_hpa.R      (from the project folder)
# =============================================================================

## ---- 0. Settings ------------------------------------------------------------
set.seed(2026)
options(stringsAsFactors = FALSE, timeout = 1800)
N_TOP_BLOOD  <- 50      # top meta-blood genes by p
N_TOP_SN     <- 50      # top meta-SN (incl. GSE7621) genes by p
STRING_SCORE <- c(medium = 400, high = 700)
CALLER       <- "PD_blood_brain_project"
OUT <- "results/protein"; RAW <- file.path(OUT, "raw")
dir.create(RAW, recursive = TRUE, showWarnings = FALSE)

for (p in c("httr", "igraph", "ggplot2")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
suppressPackageStartupMessages({ library(httr); library(igraph); library(ggplot2) })

# GET/POST with on-disk cache and retries
cached <- function(file, fetch) {
  f <- file.path(RAW, file)
  if (file.exists(f) && file.size(f) > 0) return(f)
  for (k in 1:3) {
    ok <- tryCatch({ fetch(f); file.exists(f) && file.size(f) > 0 }, error = function(e) {
      message("    attempt ", k, " failed: ", conditionMessage(e)); FALSE })
    if (ok) return(f)
    Sys.sleep(5 * k)
  }
  stop("could not download ", file)
}
get_to <- function(url, query = NULL) function(f) {
  r <- GET(url, query = query, timeout(300)); stop_for_status(r)
  writeBin(content(r, "raw"), f)
}
post_to <- function(url, body) function(f) {
  r <- POST(url, body = body, encode = "form", timeout(300)); stop_for_status(r)
  writeBin(content(r, "raw"), f)
}

## ---- 1. Candidate sets ------------------------------------------------------
g  <- read.csv("results/concordance/genes_blood_vs_SN.csv")
mb <- read.csv("results/meta/meta_blood.csv")
ms <- read.csv("results/meta/meta_SN_plus7621.csv")

both <- subset(g, p_blood < 0.05 & p_SN < 0.05)
both$set_overlap <- ifelse(sign(both$g_blood) == sign(both$g_SN), "concordant", "discordant")
blood_top <- head(mb[order(mb$p), "gene"], N_TOP_BLOOD)
sn_top    <- head(ms[order(ms$p), "gene"], N_TOP_SN)

cand <- data.frame(gene = unique(c(both$gene, blood_top, sn_top)))
cand$concordant  <- cand$gene %in% both$gene[both$set_overlap == "concordant"]
cand$discordant  <- cand$gene %in% both$gene[both$set_overlap == "discordant"]
cand$blood_top50 <- cand$gene %in% blood_top
cand$SN_top50    <- cand$gene %in% sn_top
cand <- merge(cand, g[, c("gene", "g_blood", "p_blood", "fdr_blood", "g_SN", "p_SN", "fdr_SN")],
              by = "gene", all.x = TRUE)
# SN-top genes absent from the primary SN set: take their effect from SN+7621
miss <- is.na(cand$g_SN)
cand$g_SN[miss] <- ms$g[match(cand$gene[miss], ms$gene)]
cand$p_SN[miss] <- ms$p[match(cand$gene[miss], ms$gene)]
miss <- is.na(cand$g_blood)
cand$g_blood[miss] <- mb$g[match(cand$gene[miss], mb$gene)]
cand$p_blood[miss] <- mb$p[match(cand$gene[miss], mb$gene)]
message(sprintf("Candidates: %d genes | concordant %d, discordant %d, blood top %d, SN top %d",
                nrow(cand), sum(cand$concordant), sum(cand$discordant), N_TOP_BLOOD, N_TOP_SN))
# Expected overlap by chance, reported for the manuscript
e_both <- mean(g$p_blood < 0.05) * mean(g$p_SN < 0.05) * nrow(g)
message(sprintf("  overlap p<0.05 in both: observed %d, expected by chance %.0f", nrow(both), e_both))

## ---- 2. UniProt -------------------------------------------------------------
message("\n[UniProt] reviewed human entries...")
fields <- "accession,gene_primary,protein_name,length,mass,cc_subcellular_location,ft_signal,ft_transmem,keyword,sequence"
chunks <- split(cand$gene, ceiling(seq_along(cand$gene) / 40))
up <- do.call(rbind, lapply(seq_along(chunks), function(i) {
  gq <- ifelse(grepl("^[A-Za-z0-9]+$", chunks[[i]]), chunks[[i]], paste0('"', chunks[[i]], '"'))
  q <- paste0("(", paste0("gene_exact:", gq, collapse = " OR "),
              ") AND organism_id:9606 AND reviewed:true")
  f <- cached(sprintf("uniprot_chunk%02d.tsv", i),
              get_to("https://rest.uniprot.org/uniprotkb/search",
                     list(query = q, fields = fields, format = "tsv", size = 500)))
  Sys.sleep(0.5)
  read.delim(f, quote = "", check.names = FALSE)
}))
names(up) <- c("uniprot", "gene_uniprot", "protein_name", "length", "mass_Da",
               "subcellular_location", "signal_peptide", "transmembrane", "keywords", "sequence")
up <- up[up$gene_uniprot %in% cand$gene, ]
up <- up[!duplicated(up$gene_uniprot), ]           # one reviewed entry per gene
up$has_signal_peptide <- nzchar(up$signal_peptide)
up$n_transmembrane    <- lengths(regmatches(up$transmembrane, gregexpr("TRANSMEM", up$transmembrane)))
up$secreted_keyword   <- grepl("Secreted", up$keywords, fixed = TRUE)
# Physicochemical properties from sequence (Peptides package)
up$pI    <- vapply(up$sequence, function(s) pI(s, pKscale = "EMBOSS"), numeric(1))
up$GRAVY <- vapply(up$sequence, function(s) hydrophobicity(s, scale = "KyteDoolittle"), numeric(1))
up$instability_index <- vapply(up$sequence, function(s) instaIndex(s), numeric(1))
up$aliphatic_index   <- vapply(up$sequence, function(s) aIndex(s), numeric(1))
up$sequence <- NULL
message(sprintf("  mapped %d of %d genes to a reviewed UniProt entry", nrow(up), nrow(cand)))

## ---- 3. STRING --------------------------------------------------------------
message("\n[STRING] network, PPI enrichment and functional enrichment...")
ids <- paste(cand$gene, collapse = "\r")
string_net <- lapply(names(STRING_SCORE), function(lv) {
  f <- cached(sprintf("string_network_%s.tsv", lv),
              post_to("https://string-db.org/api/tsv/network",
                      list(identifiers = ids, species = 9606, required_score = STRING_SCORE[[lv]],
                           caller_identity = CALLER)))
  read.delim(f, check.names = FALSE)
})
names(string_net) <- names(STRING_SCORE)

# PPI enrichment: are the candidates more connected than random proteins?
ppi_sets <- list(all = cand$gene, concordant = cand$gene[cand$concordant])
ppi <- do.call(rbind, lapply(names(ppi_sets), function(tag) {
  do.call(rbind, lapply(names(STRING_SCORE), function(lv) {
    f <- cached(sprintf("string_ppi_enrichment_%s_%s.tsv", tag, lv),
                post_to("https://string-db.org/api/tsv/ppi_enrichment",
                        list(identifiers = paste(ppi_sets[[tag]], collapse = "\r"), species = 9606,
                             required_score = STRING_SCORE[[lv]], caller_identity = CALLER)))
    cbind(set = tag, confidence = lv, read.delim(f))
  }))
}))
write.csv(ppi, file.path(OUT, "string_ppi_enrichment.csv"), row.names = FALSE)
print(ppi)

# Functional enrichment of the concordant genes against the tested-gene background
bg_f <- cached("string_ids_background.tsv",
               post_to("https://string-db.org/api/tsv/get_string_ids",
                       list(identifiers = paste(g$gene, collapse = "\r"), species = 9606,
                            limit = 1, caller_identity = CALLER)))
bg <- read.delim(bg_f, quote = "")
enr_f <- cached("string_enrichment_concordant.tsv",
                post_to("https://string-db.org/api/tsv/enrichment",
                        list(identifiers = paste(cand$gene[cand$concordant], collapse = "\r"),
                             species = 9606, caller_identity = CALLER,
                             background_string_identifiers = paste(unique(bg$stringId), collapse = "\r"))))
enr <- read.delim(enr_f, quote = "", check.names = FALSE)
write.csv(enr, file.path(OUT, "string_enrichment_concordant.csv"), row.names = FALSE)
message(sprintf("  enrichment (concordant genes, background = %d tested genes): %d terms at FDR<0.05",
                length(unique(bg$stringId)), if (nrow(enr)) sum(enr$fdr < 0.05) else 0))

# Hub analysis: degree, betweenness, closeness, Maximal Clique Centrality (MCC)
mcc <- function(gr) {
  cl <- max_cliques(gr, min = 2)
  s <- setNames(numeric(vcount(gr)), V(gr)$name)
  for (c in cl) { nm <- names(c); s[nm] <- s[nm] + factorial(length(c) - 1) }
  s
}
hubs <- lapply(names(string_net), function(lv) {
  e <- string_net[[lv]]
  if (!nrow(e)) return(NULL)
  e <- unique(e[, c("preferredName_A", "preferredName_B", "score")])
  gr <- simplify(graph_from_data_frame(e, directed = FALSE), edge.attr.comb = "max")
  h <- data.frame(gene = V(gr)$name, degree = degree(gr),
                  betweenness = betweenness(gr, normalized = TRUE),
                  closeness = closeness(gr, normalized = TRUE), MCC = mcc(gr)[V(gr)$name])
  h$hub_rank <- rank(rowMeans(cbind(rank(-h$degree), rank(-h$betweenness), rank(-h$MCC))), ties.method = "min")
  h$confidence <- lv
  write.csv(h[order(h$hub_rank), ], file.path(OUT, sprintf("string_hubs_%s.csv", lv)), row.names = FALSE)
  write.csv(e, file.path(OUT, sprintf("string_edges_%s.csv", lv)), row.names = FALSE)
  # Network figure (300 dpi): colour = direction in blood, size = degree
  gb <- cand$g_blood[match(V(gr)$name, cand$gene)]
  V(gr)$color <- ifelse(is.na(gb), "grey80", ifelse(gb > 0, "#D6604D", "#4393C3"))
  V(gr)$frame.color <- ifelse(cand$concordant[match(V(gr)$name, cand$gene)] %in% TRUE, "black", NA)
  png(file.path(OUT, sprintf("string_network_%s.png", lv)), width = 7, height = 7, units = "in", res = 300)
  lay <- layout_with_fr(gr)
  plot(gr, layout = lay, vertex.size = 3 + 2 * sqrt(degree(gr)), vertex.label.cex = 0.55,
       vertex.label.color = "black", vertex.label.family = "sans", edge.color = "grey75",
       edge.width = 0.5 + 2 * (E(gr)$score - min(E(gr)$score)),
       main = sprintf("STRING network (score >= %d): %d proteins, %d edges", STRING_SCORE[[lv]],
                      vcount(gr), ecount(gr)))
  legend("bottomleft", bty = "n", cex = 0.7, pt.cex = 1.4, pch = 21,
         pt.bg = c("#D6604D", "#4393C3", "white"), col = c(NA, NA, "black"),
         legend = c("up in PD blood", "down in PD blood", "black ring = blood-SN concordant"))
  dev.off()
  message(sprintf("  STRING %s (>= %d): %d proteins connected, %d edges; top hubs: %s", lv,
                  STRING_SCORE[[lv]], vcount(gr), ecount(gr),
                  paste(head(h$gene[order(h$hub_rank)], 10), collapse = ", ")))
  h
})
names(hubs) <- names(string_net)

## ---- 4. Human Protein Atlas -------------------------------------------------
message("\n[HPA] downloading the gene table (one-time, ~7 MB)...")
hpa_zip <- tryCatch(cached("proteinatlas.tsv.zip", get_to("https://www.proteinatlas.org/download/proteinatlas.tsv.zip")),
                    error = function(e) cached("proteinatlas.tsv.zip", get_to("https://www.proteinatlas.org/download/tsv/proteinatlas.tsv.zip")))
inner <- unzip(hpa_zip, list = TRUE)$Name[1]
hpa <- read.delim(unz(hpa_zip, inner), check.names = FALSE, quote = "")
names(hpa) <- gsub('"', "", names(hpa))
hpa[] <- lapply(hpa, function(x) if (is.character(x)) gsub('"', "", x) else x)
pick <- function(pat) { n <- grep(pat, names(hpa), ignore.case = TRUE, value = TRUE); if (length(n)) n[1] else NA }
cols <- c(gene = pick("^Gene$"), ensembl = pick("^Ensembl$"),
          secretome = pick("^Secretome location$"),
          blood_IM = pick("Blood concentration.*IM"), blood_MS = pick("Blood concentration.*MS"),
          blood_cell_spec = pick("RNA blood cell specificity$"),
          blood_cell_type = pick("RNA blood cell specific nTPM"),
          single_cell_spec = pick("RNA single cell type specificity$"),
          single_cell_type = pick("RNA single cell type specific nCPM"),
          brain_spec = pick("RNA brain regional specificity$"),
          tissue_spec = pick("RNA tissue specificity$"),
          protein_class = pick("^Protein class$"))
message("  HPA columns used: ", paste(names(cols), cols, sep = "=", collapse = " | "))
if (is.na(cols["gene"])) stop("HPA table has no 'Gene' column - check the download")
h <- hpa[, na.omit(cols), drop = FALSE]; names(h) <- names(cols)[!is.na(cols)]
h <- h[h$gene %in% cand$gene & !duplicated(h$gene), ]
num <- function(x) suppressWarnings(as.numeric(x))
h$plasma_detected_IM <- !is.na(num(h$blood_IM))
h$plasma_detected_MS <- !is.na(num(h$blood_MS))
h$secreted_to_blood  <- grepl("Secreted to blood", h$secretome, fixed = TRUE)
rm(hpa); invisible(gc())

## ---- 5. Ranked candidate table ----------------------------------------------
res <- merge(cand, up, by.x = "gene", by.y = "gene_uniprot", all.x = TRUE)
res <- merge(res, h, by = "gene", all.x = TRUE)
for (lv in names(hubs)) if (!is.null(hubs[[lv]])) {
  hh <- hubs[[lv]]
  res[[paste0("degree_", lv)]]   <- hh$degree[match(res$gene, hh$gene)]
  res[[paste0("hub_rank_", lv)]] <- hh$hub_rank[match(res$gene, hh$gene)]
}
if (is.null(res$degree_medium))   res$degree_medium   <- 0
if (is.null(res$hub_rank_medium)) res$hub_rank_medium <- NA
res$degree_medium[is.na(res$degree_medium)] <- 0
res$is_hub <- !is.na(res$hub_rank_medium) & res$hub_rank_medium <= max(10, ceiling(0.1 * sum(res$degree_medium > 0)))
res$measurable_in_plasma <- res$plasma_detected_IM %in% TRUE | res$plasma_detected_MS %in% TRUE |
                            res$secreted_to_blood %in% TRUE
res$cell_surface <- res$n_transmembrane > 0 & grepl("Cell membrane", res$subcellular_location)
# Composite priority (transparent, additive): blood-brain concordance 3, plasma 2, hub 1, surface 1
res$priority_score <- 3 * res$concordant + 2 * res$measurable_in_plasma + 1 * res$is_hub +
                      1 * (res$cell_surface %in% TRUE)
res <- res[order(-res$priority_score, res$p_blood), ]
write.csv(res, file.path(OUT, "candidates_annotated.csv"), row.names = FALSE)

summ <- data.frame(
  set = c("all candidates", "concordant", "discordant", "blood top50", "SN top50"),
  n = c(nrow(res), sum(res$concordant), sum(res$discordant), sum(res$blood_top50), sum(res$SN_top50)),
  uniprot_mapped = c(sum(!is.na(res$uniprot)), with(res, c(sum(!is.na(uniprot[concordant])),
                     sum(!is.na(uniprot[discordant])), sum(!is.na(uniprot[blood_top50])), sum(!is.na(uniprot[SN_top50]))))),
  plasma_measurable = c(sum(res$measurable_in_plasma), with(res, c(sum(measurable_in_plasma[concordant]),
                     sum(measurable_in_plasma[discordant]), sum(measurable_in_plasma[blood_top50]), sum(measurable_in_plasma[SN_top50])))),
  in_STRING_network = c(sum(res$degree_medium > 0), with(res, c(sum(degree_medium[concordant] > 0),
                     sum(degree_medium[discordant] > 0), sum(degree_medium[blood_top50] > 0), sum(degree_medium[SN_top50] > 0)))))
write.csv(summ, file.path(OUT, "protein_summary.csv"), row.names = FALSE)
message("\n==== Summary ===="); print(summ)
message("\nTop 15 prioritised candidates:")
print(head(res[, c("gene", "concordant", "g_blood", "p_blood", "g_SN", "p_SN", "measurable_in_plasma",
                   "is_hub", "cell_surface", "priority_score")], 15), row.names = FALSE)

# Plasma detectability by set (figure, 300 dpi)
pd <- data.frame(set = rep(summ$set[-1], 2),
                 status = rep(c("measurable in plasma", "not reported"), each = 4),
                 n = c(summ$plasma_measurable[-1], summ$n[-1] - summ$plasma_measurable[-1]))
p <- ggplot(pd, aes(set, n, fill = status)) + geom_col(width = 0.65) +
  scale_fill_manual(values = c("measurable in plasma" = "#B2182B", "not reported" = "grey80")) +
  labs(x = NULL, y = "Genes", fill = NULL,
       title = "Plasma detectability of candidate proteins (HPA immunoassay / MS / secreted to blood)") +
  theme_bw(base_size = 10) + theme(legend.position = "top")
ggsave(file.path(OUT, "plasma_detectability.png"), p, width = 6.5, height = 4, dpi = 300)

writeLines(c(capture.output(sessionInfo()),
             paste("STRING, UniProt and HPA responses cached in", RAW, "on", Sys.Date())),
           file.path(OUT, "sessionInfo_03.txt"))
message("\nDone. Key files: results/protein/candidates_annotated.csv, string_hubs_medium.csv,\n",
        "string_ppi_enrichment.csv, string_enrichment_concordant.csv, protein_summary.csv")
