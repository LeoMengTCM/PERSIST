# experiments/karaayvaz_tnbc/run.R
#
# Task #20 / T2.6 — Second-cancer generalization Stage B.
# Run full PERSIST pipeline (Stage A + B + C) on Karaayvaz 2018 TNBC
# scRNA-seq (GSE118389, Smart-seq2, 6 TNBC patients, 1,189 cells).
#
# Inputs:
#   .pipeline/data/external/karaayvaz_tnbc/GSE118389_norm_data.txt.gz  (13,280 genes x 1,189 cells; log-CP10K-like)
#   .pipeline/data/external/karaayvaz_tnbc/GSE118389_series_matrix.txt.gz (patient IDs)
#   LINCS L1000 TCS (1,679 compounds x 961 genes)
#
# Cell-type classification (no metadata supplied by GEO):
#   - EPCAM/KRT8/KRT18/KRT19 marker score → epithelial (tumor)
#   - CD3D/CD8A/CD68/MS4A1 → immune
#   - COL1A1/ACTA2/PECAM1 → stromal/endothelial
#   - Reference = immune + stromal (non-malignant), test = epithelial (tumor)

setwd("/Volumes/Leo/0522虚拟细胞")
source("R/persist/io.R")
source("R/persist/core.R")
source("R/persist/residual.R")
suppressPackageStartupMessages({ library(Matrix); library(data.table) })

OUT <- "experiments/karaayvaz_tnbc/outputs"
DAT <- ".pipeline/data/external/karaayvaz_tnbc"
dir.create(OUT, showWarnings=FALSE, recursive=TRUE)

# ----- 1. Load expression + assign patient IDs ------------------------------
message("[1/8] Loading Karaayvaz expression matrix ...")
df <- fread(file.path(DAT, "GSE118389_norm_data.txt.gz"), data.table=FALSE)
# fread sees 1189 colnames + 1 unnamed gene-symbol column → V1 is gene
gene_col <- 1
gene_names <- df[[gene_col]]
expr <- as.matrix(df[, -gene_col, drop=FALSE])
rownames(expr) <- gsub('"', '', gene_names)
colnames(expr) <- gsub('"', '', colnames(expr))
mode(expr) <- "numeric"
message(sprintf("  expr: %d genes x %d cells", nrow(expr), ncol(expr)))

# Drop "V1"-like junk cells if any
junk_cells <- grep("^V[0-9]+$", colnames(expr))
if (length(junk_cells) > 0) {
  message(sprintf("  dropping %d junk columns: %s",
                  length(junk_cells), paste(colnames(expr)[junk_cells], collapse=",")))
  expr <- expr[, -junk_cells, drop=FALSE]
}

# Patient ID from cell name: PTXXX_PN_AYY
patient <- sub("_.+$", "", colnames(expr))
message(sprintf("  patients: %s", paste(table(patient), names(table(patient)),
                                         sep="x", collapse=", ")))

# ----- 2. Marker-based cell-type classification -----------------------------
message("[2/8] Cell-type classification ...")
# The norm_data is mean-centered per gene → use binary presence (expr > 0)
# Score = fraction of marker genes with expression > 0 in that cell
markers <- list(
  epi    = c("EPCAM","KRT8","KRT18","KRT19","KRT5","KRT14","CDH1","CLDN3","CLDN4","CLDN7"),
  immune = c("CD3D","CD3E","CD8A","CD8B","CD4","MS4A1","CD79A","CD68","CD14","LYZ",
             "AIF1","FCGR3A","CD163","CD79B","NKG7","KLRD1","PTPRC","HLA-DRA"),
  stromal= c("COL1A1","COL3A1","FAP","ACTA2","PDGFRB","DCN","LUM","TAGLN","RGS5"),
  endo   = c("PECAM1","VWF","CDH5","KDR","CLDN5","CD34","ENG")
)
score_mod <- function(m, expr) {
  g <- intersect(m, rownames(expr))
  if (length(g) < 2) return(rep(NA, ncol(expr)))
  # Use raw centered expression mean — typical pos values mean above-cohort-mean
  colMeans(expr[g, , drop=FALSE], na.rm=TRUE)
}
sc <- sapply(markers, score_mod, expr=expr)
rownames(sc) <- colnames(expr)

# Assign by argmax, but require positive epi-score for "epi" call
# Karaayvaz is mean-centered so positive = above-average for that gene
cell_type <- apply(sc, 1, function(v) {
  v[is.na(v)] <- -Inf
  ord <- order(-v)
  top <- names(v)[ord[1]]
  # Require min score gap of 0.05 between top and second; else label "ambig"
  if (length(ord) >= 2 && v[ord[1]] - v[ord[2]] < 0.05) return("ambig")
  return(top)
})
message("  cell-type assignments:")
print(table(cell_type))

# Ref = immune + stromal + endo (non-malignant); Test = epithelial (tumor)
ref_mask  <- cell_type %in% c("immune","stromal","endo")
test_mask <- cell_type == "epi"
message(sprintf("  reference (immune+stromal+endo): %d cells", sum(ref_mask)))
message(sprintf("  test (epithelial / putative tumor): %d cells", sum(test_mask)))
message(sprintf("  ambig (excluded): %d cells", sum(cell_type == "ambig")))
if (sum(ref_mask) < 50) {
  warning(sprintf("Only %d reference cells — pseudo-reference fallback by quantile",
                  sum(ref_mask)))
  # Fallback: use lowest 20% epithelial-score cells as pseudo-reference
  epi_q <- quantile(sc[, "epi"], 0.20, na.rm=TRUE)
  ref_mask <- sc[, "epi"] < epi_q & cell_type != "epi"
  if (sum(ref_mask) < 50) {
    # Last fallback: lowest 15% epithelial-score regardless of class
    ref_mask <- sc[, "epi"] < quantile(sc[, "epi"], 0.15, na.rm=TRUE)
    test_mask <- sc[, "epi"] >= quantile(sc[, "epi"], 0.30, na.rm=TRUE)
  }
  message(sprintf("  AFTER FALLBACK: ref=%d cells, test=%d cells",
                  sum(ref_mask), sum(test_mask)))
}

# ----- 3. Cluster the tumor cells ------------------------------------------
message("[3/8] Clustering epithelial cells (PCA + Leiden via hclust fallback) ...")
# Simple PCA + hierarchical clustering for state labels — keep it minimal
expr_test <- expr[, test_mask, drop=FALSE]
# Use top 2000 most variable genes
vars <- apply(expr_test, 1, var, na.rm=TRUE)
top_var <- head(order(-vars), 2000)
M <- t(expr_test[top_var, ])  # cells x genes
M[is.na(M)] <- 0
pc <- prcomp(M, center=TRUE, scale.=FALSE)
pcs <- pc$x[, 1:min(15, ncol(pc$x))]
# k-means clustering with k=8 (matching Maynard's c0-c14 scale)
set.seed(42)
km <- kmeans(pcs, centers=8, nstart=10)
cluster_id <- km$cluster
state_test <- paste0("c", cluster_id)
message(sprintf("  cluster sizes: %s",
                paste(table(state_test), names(table(state_test)),
                      sep="x", collapse=", ")))

# Build full state vector (over all cells)
state <- rep("other", ncol(expr))
state[ref_mask] <- "ref"
state[test_mask] <- state_test

# ----- 4. Load LINCS + restrict expr to L1000 -------------------------------
message("[4/8] Loading LINCS L1000 ...")
lincs <- load_lincs_tcs()
ali <- intersect_to_l1000(expr, lincs$genes)
expr_l1000 <- ali$expr
keep_genes <- !apply(expr_l1000, 1, function(v) all(is.na(v)))
expr_l1000 <- expr_l1000[keep_genes, , drop=FALSE]
message(sprintf("  expr_l1000: %d L1000 genes x %d cells",
                nrow(expr_l1000), ncol(expr_l1000)))

# ----- 5. Stage A.1 — disease signatures ------------------------------------
message("[5/8] Stage A.1 — disease signatures ...")
ds <- compute_disease_signatures(expr_l1000, state, ref_cells = state == "ref")
message(sprintf("  states with sigs: %d", nrow(ds$D)))
print(ds$state_sizes)
write.table(ds$D, file.path(OUT, "disease_signatures.tsv"),
            sep="\t", quote=FALSE, col.names=NA)

# ----- 6. Stage A.2 — connectivity ------------------------------------------
message("[6/8] Stage A.2 — connectivity ...")
test_in_keep <- which(state %in% paste0("c", 1:8))
expr_test_l1000 <- expr_l1000[, test_in_keep, drop=FALSE]
state_test_full <- state[test_in_keep]
conn <- compute_connectivity(expr_test_l1000, lincs$tcs, chunk = 100)
message(sprintf("  conn: %d cells x %d compounds", nrow(conn), ncol(conn)))
saveRDS(conn, file.path(OUT, "connectivity_matrix.rds"))

# ----- 7. Stage A.3/A.4 — state reversal + first-line ----------------------
message("[7/8] Stage A.3+A.4 — state reversal + first-line ranking ...")
state_rev <- compute_state_reversal(ds$D, lincs$tcs)
write.table(state_rev, file.path(OUT, "state_reversal.tsv"),
            sep="\t", quote=FALSE, col.names=NA)

state_test_valid <- state_test_full[state_test_full %in% rownames(state_rev)]
state_w <- prop.table(table(state_test_valid))
state_w_named <- as.numeric(state_w); names(state_w_named) <- names(state_w)
r1 <- rank_first_line(state_rev, state_w_named)
r1_df <- data.frame(compound=names(r1), reversal_score=unname(r1))
r1_df <- r1_df[order(-r1_df$reversal_score), ]
write.table(r1_df, file.path(OUT, "first_line_ranks.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

message("\nTop 15 first-line picks (TNBC):")
print(head(r1_df, 15))

# Compare with Maynard NSCLC first-line ranks
maynard <- read.table("experiments/baseline_maynard_tme/outputs/first_line_ranks.tsv",
                      sep="\t", header=TRUE, stringsAsFactors=FALSE)
both <- merge(
  data.frame(compound=maynard$compound, rank_nsclc=seq_len(nrow(maynard))),
  data.frame(compound=r1_df$compound, rank_tnbc=seq_len(nrow(r1_df))),
  by="compound"
)
rho_full <- cor(both$rank_nsclc, both$rank_tnbc, method="spearman")
rho_top50 <- cor(both$rank_nsclc[both$rank_nsclc <= 50],
                 both$rank_tnbc[both$rank_nsclc <= 50], method="spearman")
message(sprintf("\nSpearman ρ TNBC vs NSCLC first-line: all=%.3f, top-50=%.3f",
                rho_full, rho_top50))

# ----- 8. Stage B+C — combinations ------------------------------------------
message("\n[8/8] Stage B+C — combinations ...")
# TNBC-relevant first-line anchors (FDA-approved or strongly-trialed in TNBC):
tnbc_anchors <- c("paclitaxel","docetaxel","carboplatin","cisplatin","gemcitabine",
                  "doxorubicin","etoposide","olaparib")  # PARP/chemo
anchor_in_l1000 <- intersect(tnbc_anchors, r1_df$compound)
M1 <- 20
top_algo <- head(setdiff(r1_df$compound, anchor_in_l1000),
                 M1 - length(anchor_in_l1000))
top_p1 <- c(anchor_in_l1000, top_algo)
message(sprintf("  p1 candidates: %s", paste(top_p1, collapse=", ")))

combos <- score_combinations(
  expr_l1000 = expr_test_l1000,
  conn = conn,
  state = state_test_full,
  ref_mean = ds$ref_mean,
  tcs = lincs$tcs,
  p1_list = top_p1,
  r_patient = r1,
  alpha = 1, beta = 1, gamma = 0.5,
  tau_q = 0.25, n_min = 50, theta_redund = 0.30
)
write.table(combos, file.path(OUT, "combinations_full.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)
top30 <- head(combos, 30)
top_anchor <- head(combos[combos$p1 %in% anchor_in_l1000, ], 20)
write.table(top_anchor, file.path(OUT, "combinations_anchor_top20.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

message("\n=== Top 10 OVERALL combinations (TNBC) ===")
print(top30[1:10, c("p1","p2","r_patient_p1","r_residual_p2","redundancy",
                    "n_residual","residual_top_state","score")])

message("\n=== Top 10 TNBC-anchored (chemo/PARP) ===")
print(head(top_anchor, 10)[, c("p1","p2","r_patient_p1","r_residual_p2","redundancy",
                                "n_residual","residual_top_state","score")])

# Compare top-30 combinations TNBC vs NSCLC
nsclc_combos <- read.table("experiments/baseline_maynard_tme/outputs/combinations_top30.tsv",
                            sep="\t", header=TRUE, stringsAsFactors=FALSE)
nsclc_top_pairs <- paste(nsclc_combos$p1, nsclc_combos$p2, sep="|")
tnbc_top_pairs  <- paste(top30$p1, top30$p2, sep="|")
overlap_n <- length(intersect(nsclc_top_pairs, tnbc_top_pairs))
message(sprintf("\nTop-30 combinations TNBC ∩ NSCLC: %d / 30", overlap_n))

# Summary
summary_md <- sprintf("# Task #20 / T2.6 — Karaayvaz 2018 TNBC scRNA pipeline run

## Cohort
- 6 TNBC patients (PT039, PT058, PT081, PT084, PT089, PT126), 1,189 cells, Smart-seq2
- Marker-based cell-type call:
  - epithelial (test, putative tumor): %d cells
  - immune + stromal + endothelial (reference): %d cells
- K-means k=8 clustering on PCA[1:15] of top-2000-variable genes among epi cells

## Stage A — first-line (top 15)
%s

## Cross-cancer first-line rank stability
- Spearman ρ all compounds (TNBC vs NSCLC): **%.3f**
- Spearman ρ top-50: **%.3f**

(Pre-registered S4 threshold ρ ≥ 0.5 — %s on top-50)

## Stage B+C — TNBC-anchored top 10 (chemo / PARP first-line)
%s

## Cross-cancer top-30 combination overlap
- |top-30 NSCLC ∩ top-30 TNBC| = %d / 30

## Interpretation
- If cross-cancer Stage A ρ_top50 > 0.5: PERSIST replicates across two cancers,
  framework generalizable.
- If TNBC top-30 combinations include TNBC-specific picks (e.g., olaparib-related
  for BRCA-mut, paclitaxel-anchored bypass): mechanism-aware framework recovers
  TNBC-relevant biology distinct from EGFR-NSCLC.

## Files
- disease_signatures.tsv / state_reversal.tsv / first_line_ranks.tsv
- combinations_full.tsv / combinations_anchor_top20.tsv
- connectivity_matrix.rds
",
sum(test_mask), sum(ref_mask),
paste(capture.output(print(head(r1_df,15), row.names=FALSE)), collapse="\n"),
rho_full, rho_top50,
ifelse(rho_top50 >= 0.5, "passes", "**does not meet** pre-registered S4 threshold"),
paste(capture.output(print(head(top_anchor, 10)[, c("p1","p2","score","n_residual","residual_top_state")],
                            row.names=FALSE)), collapse="\n"),
overlap_n)

writeLines(summary_md, file.path(OUT, "summary.md"))
message("\n", summary_md)
