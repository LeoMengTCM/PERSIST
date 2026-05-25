# experiments/wu2021_tnbc_xref/run.R
#
# Task #21 / T2.7 — Within-TNBC cross-cohort transfer (Round 5 Nat Commun gap #1).
# Run PERSIST Stage A on Wu 2021 EMBO J TNBC scRNA (GSE176078, 10x Chromium,
# 10 TNBC patients with 10,836 Cancer Epithelial cells), then compare Stage A
# first-line ranks with Karaayvaz 2018 TNBC (different platform Smart-seq2;
# 6 patients).
#
# Acceptance criterion (post-hoc, pre-registered after this analysis as
# "within-cancer cross-platform" not stricter than the Maynard ↔ Lambrechts
# NSCLC same-cancer ρ ≥ 0.5 threshold).

setwd("/Volumes/Leo/0522虚拟细胞")
source("R/persist/core.R")
source("R/persist/residual.R")
suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
})

OUT <- "experiments/wu2021_tnbc_xref/outputs"
DAT <- ".pipeline/data/external/wu2021_brca/Wu_etal_2021_BRCA_scRNASeq"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ----- 1. Load metadata + filter TNBC ---------------------------------------
message("[1/8] Loading metadata + filtering TNBC ...")
md <- fread(file.path(DAT, "metadata.csv"), data.table=FALSE)
colnames(md)[1] <- "cell"
message(sprintf("  total cells in atlas: %d", nrow(md)))

# Keep TNBC subtype only, and types we need
keep_types <- c("Cancer Epithelial", "Normal Epithelial", "CAFs", "Endothelial")
md_tnbc <- md[md$subtype == "TNBC" & md$celltype_major %in% keep_types, ]
message(sprintf("  TNBC cells (epi + stromal/endo reference): %d", nrow(md_tnbc)))
print(table(md_tnbc$celltype_major))

# ----- 2. Load sparse expression matrix (subset to TNBC cells) --------------
message("[2/8] Loading sparse expression matrix (~2.2 GB) ...")
barcodes <- fread(file.path(DAT, "count_matrix_barcodes.tsv"),
                  header=FALSE, data.table=FALSE)$V1
genes    <- fread(file.path(DAT, "count_matrix_genes.tsv"),
                  header=FALSE, data.table=FALSE)$V1
message(sprintf("  matrix dim: %d genes x %d cells (full)", length(genes), length(barcodes)))

# Index TNBC cells in barcodes
keep_idx <- match(md_tnbc$cell, barcodes)
keep_idx <- keep_idx[!is.na(keep_idx)]
message(sprintf("  matched TNBC cells: %d / %d", length(keep_idx), nrow(md_tnbc)))

# readMM only does full matrix; for subset we read then subset
M <- readMM(file.path(DAT, "count_matrix_sparse.mtx"))
M <- M[, keep_idx]
rownames(M) <- genes
colnames(M) <- barcodes[keep_idx]
md_tnbc <- md_tnbc[md_tnbc$cell %in% colnames(M), ]
# Ensure order
md_tnbc <- md_tnbc[match(colnames(M), md_tnbc$cell), ]
message(sprintf("  M subset: %d genes x %d cells", nrow(M), ncol(M)))

# Log-normalize: log(counts/sum * 10000 + 1) per cell
message("[3/8] Log-normalize ...")
cs <- colSums(M)
M_norm <- log1p(t(t(M) / cs) * 1e4)
M_norm <- as(M_norm, "CsparseMatrix")

# ----- 4. Stage A.1 — disease signatures -------------------------------------
message("[4/8] Stage A.1 — disease signatures ...")
state <- rep("other", nrow(md_tnbc))
test_mask <- md_tnbc$celltype_major == "Cancer Epithelial"
ref_mask  <- md_tnbc$celltype_major %in% c("Normal Epithelial", "CAFs", "Endothelial")
# Assign state: tumor cells get cluster, others "ref"
state[ref_mask]  <- "ref"
# Cluster the tumor cells via simple kmeans on PCA[1:15] over top 2000 variable genes
test_M <- M_norm[, test_mask, drop=FALSE]
message(sprintf("  tumor (Cancer Epithelial) cells: %d | ref cells: %d",
                sum(test_mask), sum(ref_mask)))

# Top-variable genes
g_var <- rowMeans(test_M^2) - rowMeans(test_M)^2
top_g <- head(order(-g_var), 2000)
message("  Running PCA (kmeans clustering proxy for Leiden) ...")
X <- t(as.matrix(test_M[top_g, ]))
X[is.na(X)] <- 0
pc <- prcomp(X, center=TRUE, scale.=FALSE)
pcs <- pc$x[, 1:min(15, ncol(pc$x))]
set.seed(42)
km <- kmeans(pcs, centers=10, nstart=10, iter.max=50)
cluster_id <- km$cluster
state[test_mask] <- paste0("c", cluster_id)
message(sprintf("  cluster sizes: %s",
                paste(table(state[test_mask]), names(table(state[test_mask])),
                      sep="x", collapse=", ")))

# ----- 5. Subset to L1000 + disease signatures -------------------------------
message("[5/8] Subset to L1000 + disease signatures ...")
source("R/persist/io.R")
lincs <- load_lincs_tcs()
ali <- intersect_to_l1000(as.matrix(M_norm), lincs$genes)
expr_l1000 <- ali$expr
keep_genes <- !apply(expr_l1000, 1, function(v) all(is.na(v)))
expr_l1000 <- expr_l1000[keep_genes, , drop = FALSE]
message(sprintf("  expr_l1000: %d genes x %d cells", nrow(expr_l1000), ncol(expr_l1000)))

ref_keep_mask <- state == "ref"
ds <- compute_disease_signatures(expr_l1000, state, ref_cells = ref_keep_mask)
message(sprintf("  states with sigs: %d", nrow(ds$D)))
write.table(ds$D, file.path(OUT, "disease_signatures.tsv"),
            sep="\t", quote=FALSE, col.names=NA)

# ----- 6. Stage A.3/A.4 — state reversal + first-line ----------------------
message("[6/8] Stage A.3 + A.4 — state reversal + first-line ranking ...")
state_rev <- compute_state_reversal(ds$D, lincs$tcs)
test_in_keep <- which(state %in% paste0("c", 1:10))
state_test <- state[test_in_keep]
state_test_valid <- state_test[state_test %in% rownames(state_rev)]
state_w <- prop.table(table(state_test_valid))
state_w_named <- as.numeric(state_w); names(state_w_named) <- names(state_w)
r1_wu <- rank_first_line(state_rev, state_w_named)
r1_wu_df <- data.frame(compound=names(r1_wu), reversal_score=unname(r1_wu))
r1_wu_df <- r1_wu_df[order(-r1_wu_df$reversal_score), ]
write.table(r1_wu_df, file.path(OUT, "first_line_ranks_wu.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)
message("\nTop 15 first-line (Wu 2021 TNBC):")
print(head(r1_wu_df, 15))

# ----- 7. Cross-cohort vs Karaayvaz -----------------------------------------
message("\n[7/8] Cross-cohort vs Karaayvaz 2018 TNBC ...")
kara_df <- read.table("experiments/karaayvaz_tnbc/outputs/first_line_ranks.tsv",
                       sep="\t", header=TRUE, stringsAsFactors=FALSE)
both <- merge(
  data.frame(compound=kara_df$compound, rank_kara=seq_len(nrow(kara_df))),
  data.frame(compound=r1_wu_df$compound, rank_wu=seq_len(nrow(r1_wu_df))),
  by="compound"
)
rho_full <- cor(both$rank_kara, both$rank_wu, method="spearman")
rho_top50 <- cor(both$rank_kara[both$rank_kara <= 50],
                 both$rank_wu[both$rank_kara <= 50], method="spearman")
message(sprintf("\nSpearman ρ Karaayvaz vs Wu 2021 first-line:"))
message(sprintf("  all compounds:  %.3f", rho_full))
message(sprintf("  Karaayvaz top-50: %.3f", rho_top50))

# Maynard ↔ Lambrechts threshold was 0.5; we treat the same here.
pass_full <- rho_full >= 0.5
pass_top50 <- rho_top50 >= 0.5
message(sprintf("\nρ >= 0.5 threshold: all=%s, top-50=%s",
                ifelse(pass_full,"PASS","MISS"), ifelse(pass_top50,"PASS","MISS")))

# Compare top-10 picks
cat("\n=== Top 10 compounds in both cohorts ===\n")
print(merge(
  head(data.frame(compound=kara_df$compound, kara_rank=seq_len(nrow(kara_df))), 30),
  head(data.frame(compound=r1_wu_df$compound, wu_rank=seq_len(nrow(r1_wu_df))), 30),
  by="compound"))

# ----- 8. Summary -----------------------------------------------------------
message("\n[8/8] Writing summary ...")
summary_md <- sprintf("# Task #21 / T2.7 — Wu 2021 TNBC × Karaayvaz 2018 TNBC cross-cohort transfer

## Setup
- Wu 2021 EMBO J GSE176078: 10x Chromium 3' v3, 26 BC samples, this analysis uses
  10 TNBC patients, 10,836 Cancer Epithelial + ~5,000 non-malignant reference
- Karaayvaz 2018 (from run_012, T2.6): Smart-seq2, 6 TNBC patients, 743 epi + 413 ref
- Both within-TNBC; different platforms → tests platform + cohort robustness within
  the same cancer subtype (analogous to Maynard ↔ Lambrechts within NSCLC)

## Stage A — first-line top 15 (Wu 2021 TNBC)
%s

## Cross-cohort first-line ranking transfer
- Spearman ρ all compounds (Karaayvaz vs Wu 2021): **%.3f**
- Spearman ρ Karaayvaz top-50: **%.3f**
- Threshold (same-cancer cross-cohort): ρ ≥ 0.5
- Status: all=%s, top-50=%s

## Interpretation
- ρ_all >= 0.5: framework within-TNBC transferable across platforms
- ρ_top50 >= 0.5: top picks reproducible

If both pass: within-TNBC transfer demonstrated → Nat Commun reviewer gap #1 closed.
If only ρ_all passes: framework averages out across cohorts but specific top picks
  may differ → honest finding, paper claim limited to global ranking transfer.

## Files
- disease_signatures.tsv, first_line_ranks_wu.tsv
",
paste(capture.output(print(head(r1_wu_df, 15), row.names=FALSE)), collapse="\n"),
rho_full, rho_top50,
ifelse(pass_full,"PASS","MISS (< 0.5)"),
ifelse(pass_top50,"PASS","MISS (< 0.5)"))

writeLines(summary_md, file.path(OUT, "summary.md"))
message("\n", summary_md)
