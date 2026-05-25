# experiments/algo_compare/run_persist_vs_baseline.R
#
# Task #14 / T1.2 — scFOCAL-original (mean-cell-discordance) vs PERSIST
# (residual-driven) on Maynard EGFR-mut cohort.
#
# Both methods score combinations (p1, p2) over the same input (Stage A
# disease signatures, cell × compound connectivity). They differ in HOW they
# integrate p2 information given p1:
#
#   scFOCAL-original (baseline, "mean-TCS"):
#     score_orig(p1, p2) = mean over all cells c of (-Spearman(x_c, (T_p1 + T_p2)/2))
#     I.e., averaged cell-level discordance to the joint TCS — no residual concept,
#     no patient-level first-line term, no redundancy penalty.
#
#   PERSIST (ours):
#     score_R(p1, p2) = alpha*R(patient, p1) + beta*R_res(p1, p2) - gamma*redund(p1, p2)
#     The residual-driven part is the new contribution.
#
# Comparison metrics:
#   1) Cohen's kappa on top-30 set agreement (low kappa = methods disagree → ours is novel)
#   2) Precision@30 against a curated list of "clinically relevant EGFR-i partners"
#      among L1000 compounds (MEK-i / AKT-i / PI3K-i / mTOR-i / IGF1R-i / chemo / HER-i)
#      separately for EGFR-TKI-anchored top-30 of each method
#   3) For both, count how many top-30 combos contain an EGFR TKI as p1

setwd("/Volumes/Leo/0522虚拟细胞")
source("R/persist/io.R")
source("R/persist/core.R")
source("R/persist/residual.R")

suppressPackageStartupMessages({
  library(Matrix)
})

OUT <- "experiments/algo_compare/outputs"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
BASE_OUT <- "experiments/baseline_maynard_tme/outputs"

# ----- 1. Reload data (cheap, reuse caches) ----------------------------------
message("[1/6] Reloading data + caches ...")
m <- load_maynard_all()
lincs <- load_lincs_tcs()
md <- m$meta
md$cluster <- as.character(md$seurat_clusters)

ref_types <- c("alveolar type 2 cell","alveolar type 1 cell","club cell",
               "ciliated cell","basal cell")
ref_idx  <- which(md$Final_annotation %in% ref_types)
test_idx <- which(md$Final_annotation == "tumor" & md$driver_gene == "EGFR")
state <- rep("other", nrow(md))
state[ref_idx]  <- "ref"
state[test_idx] <- paste0("c", md$cluster[test_idx])
keep_cells <- which(state %in% c("ref", paste0("c", unique(md$cluster[test_idx]))))
expr <- m$data[, keep_cells]
state_keep <- state[keep_cells]

ali <- intersect_to_l1000(expr, lincs$genes)
expr_l1000 <- ali$expr
keep_genes <- !apply(expr_l1000, 1, function(v) all(is.na(v)))
expr_l1000 <- expr_l1000[keep_genes, , drop = FALSE]
egfr_in_keep <- which(state_keep != "ref")
expr_egfr <- expr_l1000[, egfr_in_keep, drop = FALSE]
state_egfr <- state_keep[egfr_in_keep]

conn <- readRDS(file.path(BASE_OUT, "connectivity_matrix.rds"))  # cell × compound (Spearman)
stopifnot(nrow(conn) == ncol(expr_egfr))

r1_df <- read.table(file.path(BASE_OUT, "first_line_ranks.tsv"), sep="\t",
                    header=TRUE, stringsAsFactors=FALSE)
r1 <- setNames(r1_df$reversal_score, r1_df$compound)

# ----- 2. p1 candidate set (same as v2 baseline) -----------------------------
M1 <- 20
egfr_tkis <- c("gefitinib","afatinib","erlotinib","trametinib","cobimetinib")
egfr_tki_in_l1000 <- intersect(egfr_tkis, r1_df$compound)
top_algo <- head(setdiff(r1_df$compound, egfr_tki_in_l1000), M1 - length(egfr_tki_in_l1000))
top_p1 <- c(egfr_tki_in_l1000, top_algo)
message(sprintf("  p1 candidates (n=%d): %s",
                length(top_p1), paste(top_p1, collapse=",")))

# ----- 3. scFOCAL-original baseline scorer ----------------------------------
message("[2/6] Computing scFOCAL-original (mean-TCS) combination scores ...")

# Build aligned TCS matrix (compound × gene) on the same L1000 gene set
common_g <- intersect(rownames(expr_egfr), colnames(lincs$tcs))
tcs <- lincs$tcs[, common_g, drop = FALSE]
expr_egfr_a <- expr_egfr[common_g, , drop = FALSE]

# Helper: Spearman ρ between every cell and a single signature vector
spearman_cells_vs_sig <- function(expr_m, sig) {
  # expr_m: gene × cell, sig: gene-length numeric
  d_rank <- rank(sig, ties.method="average", na.last="keep")
  E_rank <- apply(expr_m, 2, rank, ties.method="average", na.last="keep")
  d_c <- d_rank - mean(d_rank, na.rm=TRUE)
  E_c <- E_rank - colMeans(E_rank, na.rm=TRUE)[col(E_rank)]
  # column-wise sd
  n <- nrow(E_rank)
  d_sd <- sqrt(sum(d_c^2, na.rm=TRUE)/(n-1))
  E_sd <- apply(E_c, 2, function(v) sqrt(sum(v^2, na.rm=TRUE)/(n-1)))
  cov_v <- as.numeric(t(E_c) %*% d_c / (n-1))
  cov_v / (d_sd * E_sd)
}

# We only need scoring for (p1 ∈ top_p1) × (p2 ∈ all 1679 compounds)
all_p2 <- rownames(tcs)
score_orig <- matrix(NA_real_, nrow=length(top_p1), ncol=length(all_p2),
                     dimnames=list(top_p1, all_p2))

# Pre-rank expression once across cells for speed
E_rank <- apply(expr_egfr_a, 2, rank, ties.method="average", na.last="keep")
n_g <- nrow(E_rank)
E_c <- sweep(E_rank, 2, colMeans(E_rank, na.rm=TRUE), "-")
E_sd <- apply(E_c, 2, function(v) sqrt(sum(v^2, na.rm=TRUE)/(n_g-1)))

corr_cells_vs_sig <- function(sig) {
  d_rank <- rank(sig, ties.method="average", na.last="keep")
  d_c <- d_rank - mean(d_rank, na.rm=TRUE)
  d_sd <- sqrt(sum(d_c^2, na.rm=TRUE)/(n_g-1))
  cov_v <- as.numeric(t(E_c) %*% d_c / (n_g-1))
  cov_v / (d_sd * E_sd)
}

t0 <- Sys.time()
for (i in seq_along(top_p1)) {
  p1 <- top_p1[i]
  T_p1 <- tcs[p1, ]
  for (j in seq_along(all_p2)) {
    p2 <- all_p2[j]
    if (p2 == p1) next
    T_combine <- (T_p1 + tcs[p2, ]) / 2
    rho_cells <- corr_cells_vs_sig(T_combine)
    # mean cell-level discordance = mean(-rho) over cells
    score_orig[i, j] <- -mean(rho_cells, na.rm=TRUE)
  }
  if (i %% 5 == 0) message(sprintf("    p1 %d/%d done, elapsed %.1f min",
                                   i, length(top_p1),
                                   as.numeric(difftime(Sys.time(), t0, units="mins"))))
}
message(sprintf("  scFOCAL-original done; %.1f min total",
                as.numeric(difftime(Sys.time(), t0, units="mins"))))

# Flatten to long form
orig_combos <- expand.grid(p1=top_p1, p2=all_p2, stringsAsFactors=FALSE)
orig_combos$score <- as.numeric(score_orig)
orig_combos <- orig_combos[!is.na(orig_combos$score) & orig_combos$p1 != orig_combos$p2, ]
orig_combos <- orig_combos[order(-orig_combos$score), ]
write.table(orig_combos, file.path(OUT, "scfocal_original_combos.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)
top30_orig <- head(orig_combos, 30)

# ----- 4. PERSIST top-30 from our existing run -----------------------------
message("[3/6] Loading PERSIST combinations from run_005 ...")
sfr_combos <- read.table(file.path(BASE_OUT, "combinations_full.tsv"),
                         sep="\t", header=TRUE, stringsAsFactors=FALSE)
top30_R <- head(sfr_combos[order(-sfr_combos$score), ], 30)

# ----- 5. Curated EGFR-i partner positives -----------------------------------
message("[4/6] Defining curated EGFR-i partner positives in L1000 ...")
# Mechanistic partners with clinical rationale or published bench evidence
curated <- list(
  MEK_i = c("trametinib","selumetinib","cobimetinib","PD-0325901","AZD-8330",
            "U-0126","binimetinib"),
  AKT_i = c("A-443654","GSK-2110183","MK-2206","capivasertib","AZD-5363",
            "ipatasertib","afuresertib"),
  PI3K_i = c("buparlisib","voxtalisib","PI-103","GDC-0941","alpelisib",
             "BKM-120","pictilisib","GSK-2126458","BEZ-235","wortmannin",
             "LY-294002","ZSTK-474","dactolisib","BYL-719","GDC-0980"),
  mTOR_i = c("rapamycin","sirolimus","everolimus","OSI-027","torin","torin-1",
             "torin-2","AZD-8055","temsirolimus","INK-128","sapanisertib"),
  IGF1R_i = c("NVP-AEW541","BMS-754807","linsitinib","OSI-906","picropodophyllin",
              "AG-1024","NVP-ADW742"),
  HSP90_i = c("tanespimycin","geldanamycin","withaferin-a","NVP-AUY922",
              "BIIB-021","luminespib","SNX-2112","17-AAG"),
  Chemo = c("cisplatin","paclitaxel","docetaxel","pemetrexed","gemcitabine",
            "carboplatin","etoposide","doxorubicin","vinorelbine","irinotecan"),
  HER_family = c("lapatinib","neratinib","CI-1033","canertinib"),
  MET_i = c("PHA-665752","SU-11274","crizotinib","tivantinib","JNJ-38877605",
            "PF-04217903"),
  SRC_i = c("dasatinib","saracatinib","bosutinib","KX-2-391"),
  CDK_i = c("palbociclib","ribociclib","abemaciclib","dinaciclib","flavopiridol",
            "AT-7519","SNS-032","CGP-60474")
)
all_curated <- unique(unlist(curated))
in_l1000 <- intersect(all_curated, rownames(tcs))
message(sprintf("  curated partners: %d unique, %d found in L1000 (%s)",
                length(all_curated), length(in_l1000),
                paste(in_l1000, collapse=",")))
write.table(data.frame(compound=all_curated,
                       in_l1000 = all_curated %in% rownames(tcs)),
            file.path(OUT, "curated_partners.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

# ----- 6. Metrics ------------------------------------------------------------
message("[5/6] Computing comparison metrics ...")

is_curated_partner <- function(p2) p2 %in% in_l1000

# Precision@30 — top-30 overall (any p1)
p30_orig <- sum(sapply(top30_orig$p2, is_curated_partner))
p30_R    <- sum(sapply(top30_R$p2,    is_curated_partner))

# Precision@30 — EGFR-TKI-anchored top-30 only
top30_orig_egfr <- head(orig_combos[orig_combos$p1 %in% egfr_tki_in_l1000, ], 30)
top30_R_egfr    <- head(sfr_combos[sfr_combos$p1 %in% egfr_tki_in_l1000, ][
                          order(-sfr_combos$score[sfr_combos$p1 %in% egfr_tki_in_l1000]),], 30)

p30_orig_egfr <- sum(sapply(top30_orig_egfr$p2, is_curated_partner))
p30_R_egfr    <- sum(sapply(top30_R_egfr$p2,    is_curated_partner))

# Cohen's kappa between top-30 set agreement (using "is in top-30" indicator
# over the union of compounds appearing in either top-30)
set_orig <- paste(top30_orig$p1, top30_orig$p2, sep="|")
set_R    <- paste(top30_R$p1,    top30_R$p2,    sep="|")
universe <- union(set_orig, set_R)
in_o <- universe %in% set_orig
in_r <- universe %in% set_R
# 2x2 contingency
tab <- table(in_o, in_r)
po <- sum(diag(tab)) / sum(tab)
pe <- sum(rowSums(tab)/sum(tab) * colSums(tab)/sum(tab))
kappa <- (po - pe) / (1 - pe)

set_orig_egfr <- paste(top30_orig_egfr$p1, top30_orig_egfr$p2, sep="|")
set_R_egfr    <- paste(top30_R_egfr$p1,    top30_R_egfr$p2,    sep="|")
universe_e <- union(set_orig_egfr, set_R_egfr)
in_oe <- universe_e %in% set_orig_egfr
in_re <- universe_e %in% set_R_egfr
tab_e <- table(in_oe, in_re)
po_e <- sum(diag(tab_e)) / sum(tab_e)
pe_e <- sum(rowSums(tab_e)/sum(tab_e) * colSums(tab_e)/sum(tab_e))
kappa_e <- (po_e - pe_e) / (1 - pe_e)

# Overlap counts
overlap_30 <- length(intersect(set_orig, set_R))
overlap_30_egfr <- length(intersect(set_orig_egfr, set_R_egfr))

# Fraction of top-30 with EGFR-TKI as p1
egfr_p1_frac_orig <- mean(top30_orig$p1 %in% egfr_tki_in_l1000)
egfr_p1_frac_R    <- mean(top30_R$p1    %in% egfr_tki_in_l1000)

# Save metric table
metrics <- data.frame(
  metric = c("precision@30 overall (curated EGFR-i partners as p2)",
             "precision@30 EGFR-TKI-anchored",
             "Cohen's kappa overall top-30",
             "Cohen's kappa EGFR-TKI-anchored top-30",
             "overlap |top30 ∩ top30| overall",
             "overlap |top30 ∩ top30| EGFR-TKI-anchored",
             "fraction top-30 with EGFR-TKI as p1"),
  scFOCAL_original = c(sprintf("%d/30 (%.0f%%)", p30_orig, 100*p30_orig/30),
                       sprintf("%d/30 (%.0f%%)", p30_orig_egfr, 100*p30_orig_egfr/30),
                       sprintf("%.3f", kappa),
                       sprintf("%.3f", kappa_e),
                       sprintf("%d", overlap_30),
                       sprintf("%d", overlap_30_egfr),
                       sprintf("%.0f%%", 100*egfr_p1_frac_orig)),
  scFOCAL_R = c(sprintf("%d/30 (%.0f%%)", p30_R, 100*p30_R/30),
                sprintf("%d/30 (%.0f%%)", p30_R_egfr, 100*p30_R_egfr/30),
                "—","—","—","—",
                sprintf("%.0f%%", 100*egfr_p1_frac_R)),
  stringsAsFactors=FALSE
)
write.table(metrics, file.path(OUT, "metrics.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

write.table(top30_orig, file.path(OUT, "top30_scfocal_original.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)
write.table(top30_R, file.path(OUT, "top30_scfocal_R.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)
write.table(top30_orig_egfr, file.path(OUT, "top30_egfr_scfocal_original.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)
write.table(top30_R_egfr, file.path(OUT, "top30_egfr_scfocal_R.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

# ----- 7. Summary ------------------------------------------------------------
message("[6/6] Writing summary ...")
summary_md <- sprintf("# Task #14 / T1.2 — scFOCAL-original vs PERSIST

## Setup
Same Maynard EGFR-mut cohort, same L1000, same %d p1 candidates (5 forced EGFR TKIs + 15 algo-top).
- scFOCAL-original: score(p1,p2) = mean over cells of -ρ(cell, (T_p1+T_p2)/2)
- PERSIST: score(p1,p2) = α·R(patient,p1) + β·R_res(p1,p2) - γ·redund(p1,p2)

## Curated EGFR-i partner positive set in L1000 (n=%d)
%s

## Results

| Metric | scFOCAL-original | PERSIST |
|---|---|---|
| Precision@30 overall (curated partners as p2) | %d/30 (%.0f%%) | %d/30 (%.0f%%) |
| Precision@30 EGFR-TKI-anchored | %d/30 (%.0f%%) | %d/30 (%.0f%%) |
| Top-30 with EGFR TKI as p1 | %.0f%% | %.0f%% |
| Top-30 overlap (combos in common) | %d / 30 | (same) |
| Top-30 EGFR-anchored overlap | %d / 30 | (same) |
| Cohen's kappa overall top-30 | %.3f | (paired) |
| Cohen's kappa EGFR-TKI-anchored | %.3f | (paired) |

## Top-5 scFOCAL-original (overall)
%s

## Top-5 PERSIST (overall)
%s

## Top-5 scFOCAL-original (EGFR-TKI anchored)
%s

## Top-5 PERSIST (EGFR-TKI anchored)
%s

## Interpretation
- **Low Cohen's kappa = methods make different predictions** (good — PERSIST is NOT a thin wrapper over scFOCAL).
- **Precision@30 comparison** tells the paper-defense story: if PERSIST > scFOCAL-original, residual-driven adds clinical relevance. If similar, both work.
- Top-30 with EGFR-TKI as p1: indicates whether each method spontaneously promotes clinical first-line drugs.

## Files
- `metrics.tsv` — quantitative comparison
- `top30_scfocal_{original,R}.tsv` — overall top-30 from each method
- `top30_egfr_scfocal_{original,R}.tsv` — EGFR-TKI-anchored top-30
- `scfocal_original_combos.tsv` — full original scorer output (sorted)
- `curated_partners.tsv` — positive set + L1000 availability
",
length(top_p1),
length(in_l1000), paste(in_l1000, collapse=", "),
p30_orig, 100*p30_orig/30, p30_R, 100*p30_R/30,
p30_orig_egfr, 100*p30_orig_egfr/30, p30_R_egfr, 100*p30_R_egfr/30,
100*egfr_p1_frac_orig, 100*egfr_p1_frac_R,
overlap_30, overlap_30_egfr,
kappa, kappa_e,
paste(sprintf("%d. %s + %s (score %.4f)",
              1:5, top30_orig$p1[1:5], top30_orig$p2[1:5], top30_orig$score[1:5]),
      collapse="\n"),
paste(sprintf("%d. %s + %s (score %.4f, n_res=%d, top_state=%s)",
              1:5, top30_R$p1[1:5], top30_R$p2[1:5], top30_R$score[1:5],
              top30_R$n_residual[1:5], top30_R$residual_top_state[1:5]),
      collapse="\n"),
paste(sprintf("%d. %s + %s (score %.4f)",
              1:min(5,nrow(top30_orig_egfr)),
              top30_orig_egfr$p1[1:min(5,nrow(top30_orig_egfr))],
              top30_orig_egfr$p2[1:min(5,nrow(top30_orig_egfr))],
              top30_orig_egfr$score[1:min(5,nrow(top30_orig_egfr))]),
      collapse="\n"),
paste(sprintf("%d. %s + %s (score %.4f, n_res=%d, top_state=%s)",
              1:min(5,nrow(top30_R_egfr)),
              top30_R_egfr$p1[1:min(5,nrow(top30_R_egfr))],
              top30_R_egfr$p2[1:min(5,nrow(top30_R_egfr))],
              top30_R_egfr$score[1:min(5,nrow(top30_R_egfr))],
              top30_R_egfr$n_residual[1:min(5,nrow(top30_R_egfr))],
              top30_R_egfr$residual_top_state[1:min(5,nrow(top30_R_egfr))]),
      collapse="\n"))

writeLines(summary_md, file.path(OUT, "summary.md"))
message("\n", summary_md)
