# experiments/cross_cohort_kim2020/run_v3.R — S4 cross-cohort validation on Kim 2020
#
# Goals:
#   (1) Run PERSIST Stage A on Kim 2020 LUAD malignant cells (treatment-naive)
#       with nLung normal lung epithelial as reference
#   (2) Compute Spearman ρ between Kim top-50 first-line ranks and Maynard
#   (3) Compute c8 signature score per Kim epithelial cell — should be LOW in
#       treatment-naive cohort vs Maynard erlotinib-progressed (P5 test)

setwd("/Volumes/Leo/0522虚拟细胞")
source("R/persist/io.R")
source("R/persist/core.R")
source("R/persist/residual.R")

OUT <- "experiments/cross_cohort_kim2020/outputs"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ----- Load Kim 2020 --------------------------------------------------------
message("[1/8] Loading Kim 2020 (208K cells, ~605 MB UMI matrix) ...")
t0 <- Sys.time()
k <- load_kim2020()
message(sprintf("  loaded in %.1f s — %d cells × %d genes",
                as.numeric(Sys.time()-t0, units="secs"), k$n_cells, k$n_genes))

# ----- Load LINCS + Maynard first-line ranks (for S4 comparison) ------------
message("[2/8] Loading LINCS TCS + Maynard first-line ranks (for comparison) ...")
lincs <- load_lincs_tcs()
maynard_r1 <- read.delim("experiments/baseline_maynard_tme/outputs/first_line_ranks.tsv",
                        stringsAsFactors = FALSE)
message(sprintf("  Maynard r1: %d compounds", nrow(maynard_r1)))

# ----- Subset Kim 2020 ------------------------------------------------------
md <- k$meta
is_malig <- !is.na(md$Cell_subtype) & md$Cell_subtype == "Malignant cells"
is_nlung_epi <- md$Cell_type == "Epithelial cells" & md$Sample_Origin == "nLung"

ref_idx <- which(is_nlung_epi)
test_idx <- which(is_malig)

message(sprintf("[3/8] Reference (nLung epithelial): %d cells", length(ref_idx)))
message(sprintf("       Test (Malignant cells, all sample origins): %d cells", length(test_idx)))

# Build state labels — use sample origin as state proxy (no per-cluster info from Kim annotation)
state <- rep("other", nrow(md))
state[ref_idx] <- "ref"
# For Kim malignant cells, use sample_origin as state ("tLung", "mBrain", "mLN", "tL/B", "PE")
sample_origin_label <- md$Sample_Origin[test_idx]
state[test_idx] <- paste0("s_", gsub("[^A-Za-z0-9]", "", sample_origin_label))

# Working set
keep_cells <- which(state != "other")
expr <- k$data[, keep_cells]
state_keep <- state[keep_cells]
message(sprintf("       Working set: %d cells", length(keep_cells)))

# ----- L1000 gene intersection -----------------------------------------------
message("[4/8] Intersect Kim genes with L1000 landmarks ...")
ali <- intersect_to_l1000(expr, lincs$genes)
expr_l1000 <- ali$expr
keep_genes <- !apply(expr_l1000, 1, function(v) all(is.na(v)))
expr_l1000 <- expr_l1000[keep_genes, , drop = FALSE]
message(sprintf("       expr_l1000: %d genes × %d cells",
                nrow(expr_l1000), ncol(expr_l1000)))

# ----- Stage A.1 disease signatures ------------------------------------------
message("[5/8] Stage A.1 — disease signatures per sample-origin state ...")
ref_keep_mask <- state_keep == "ref"
ds <- compute_disease_signatures(expr_l1000, state_keep, ref_cells = ref_keep_mask)
message(sprintf("  states with signatures: %d", nrow(ds$D)))
print(ds$state_sizes)
write.table(ds$D, file.path(OUT, "disease_signatures.tsv"),
            sep="\t", quote=FALSE, col.names=NA)

# ----- Stage A.3 + A.4 first-line ranking ------------------------------------
message("[6/8] Stage A.3 + A.4 — state reversal + first-line ranking ...")
state_rev <- compute_state_reversal(ds$D, lincs$tcs)
malig_state <- state_keep[state_keep != "ref"]
malig_state_valid <- malig_state[malig_state %in% rownames(state_rev)]
state_w <- prop.table(table(malig_state_valid))
state_w_named <- as.numeric(state_w); names(state_w_named) <- names(state_w)
r1_kim <- rank_first_line(state_rev, state_w_named)
r1_df_kim <- data.frame(compound = names(r1_kim), reversal_score = unname(r1_kim))
r1_df_kim <- r1_df_kim[order(-r1_df_kim$reversal_score), ]
write.table(r1_df_kim, file.path(OUT, "first_line_ranks_kim.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

# Show top 15 + EGFR TKI ranks
egfr_tkis <- c("gefitinib","afatinib","erlotinib","trametinib","cobimetinib")
message("\nKim 2020 EGFR TKI first-line ranks (out of ", nrow(r1_df_kim), "):")
tki_ranks_kim <- which(r1_df_kim$compound %in% egfr_tkis)
print(r1_df_kim[r1_df_kim$compound %in% egfr_tkis, ])

message("\nTop 15 first-line in Kim 2020:")
print(head(r1_df_kim, 15))

# ----- S4 ACCEPTANCE: Spearman ρ Maynard vs Kim top-K ranks ------------------
message("\n[7/8] === S4 acceptance: cross-cohort consistency ===")
# Align by compound
both <- merge(maynard_r1, r1_df_kim, by = "compound", suffixes = c("_maynard","_kim"))
message(sprintf("  Compounds in both: %d", nrow(both)))
# Spearman on full
rho_full <- cor(both$reversal_score_maynard, both$reversal_score_kim, method="spearman")
# Spearman restricted to Maynard top-50
maynard_top50 <- head(maynard_r1$compound, 50)
both50 <- both[both$compound %in% maynard_top50, ]
rho_top50 <- cor(both50$reversal_score_maynard, both50$reversal_score_kim, method="spearman")
# Spearman restricted to Kim top-50
kim_top50 <- head(r1_df_kim$compound, 50)
both50k <- both[both$compound %in% kim_top50, ]
rho_top50k <- cor(both50k$reversal_score_maynard, both50k$reversal_score_kim, method="spearman")

message(sprintf("  Spearman ρ (all %d compounds): %.3f", nrow(both), rho_full))
message(sprintf("  Spearman ρ (Maynard top-50):  %.3f", rho_top50))
message(sprintf("  Spearman ρ (Kim top-50):     %.3f", rho_top50k))

# Check Maynard top-10 hit count in Kim top-100
maynard_top10 <- head(maynard_r1$compound, 10)
kim_top100 <- head(r1_df_kim$compound, 100)
hit10 <- intersect(maynard_top10, kim_top100)
message(sprintf("  Maynard top-10 in Kim top-100: %d / 10 (%s)",
                length(hit10), paste(hit10, collapse=", ")))

write.table(both, file.path(OUT, "ranks_comparison.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

# ----- c8 signature score per Kim malignant cell -----------------------------
message("\n[8/8] === V3: c8 signature score on Kim 2020 malignant cells ===")
c8_up <- c("LCN2","S100P","MUC20","MUC13","MSLN","VGLL1","IGFBP3","ALOX5","PFKP","BPGM")
c8_dn <- c("NKX2-1","SFTPB","NAPSA","SFTPC")

up_hit <- intersect(c8_up, rownames(k$data))
dn_hit <- intersect(c8_dn, rownames(k$data))
message(sprintf("  c8 UP genes found in Kim: %d/%d (%s)",
                length(up_hit), length(c8_up), paste(up_hit, collapse=",")))
message(sprintf("  c8 DOWN genes found in Kim: %d/%d (%s)",
                length(dn_hit), length(c8_dn), paste(dn_hit, collapse=",")))

# Score: mean(UP) - mean(DN) per cell
malig_expr <- k$data[, is_malig]
up_score <- Matrix::colMeans(malig_expr[up_hit, , drop=FALSE])
dn_score <- Matrix::colMeans(malig_expr[dn_hit, , drop=FALSE])
c8_score <- up_score - dn_score

# Stratify by sample origin
c8_df <- data.frame(
  cell_id = colnames(malig_expr),
  sample_origin = md$Sample_Origin[is_malig],
  patient = md$Sample[is_malig],
  c8_up_score = up_score,
  c8_dn_score = dn_score,
  c8_score = c8_score
)
write.table(c8_df, file.path(OUT, "c8_signature_score_kim.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)
message("\nc8 score by sample origin in Kim 2020 malignant cells:")
agg <- aggregate(c8_score ~ sample_origin, c8_df, function(x) c(mean=mean(x), median=median(x), n=length(x)))
print(agg)

# Also report mean Maynard c8 score for reference (from baseline outputs)
message("\nReference: Maynard c8 cluster (n=951) was defined; expected: Kim treatment-naive should be lower\n")

# ----- Summary ---------------------------------------------------------------
summary_md <- sprintf(
"# Cross-cohort validation v3 — Kim 2020 (S4 acceptance)

## Cohort
- Reference: %d nLung epithelial cells (Kim 2020)
- Test: %d Malignant cells across %d sample origins
- L1000 overlap: %d / %d landmark genes

## S4 acceptance — Spearman ρ Maynard ↔ Kim first-line ranks
- All %d common compounds: **ρ = %.3f**
- Maynard top-50: **ρ = %.3f**
- Kim top-50: **ρ = %.3f**
- Maynard top-10 captured in Kim top-100: **%d / 10**

S4 threshold: ρ ≥ 0.5 → %s

## EGFR TKI ranks in Kim 2020 (treatment-naive)
%s

## V3 — c8 signature in Kim treatment-naive malignant cells
- c8 UP gene hit rate: %d / %d
- c8 DOWN gene hit rate: %d / %d
- Mean c8 score (Kim malignant cells): %.3f
- Expected: lower than Maynard erlotinib-progressed cluster c8 (P5 prediction)

Outputs: `%s/`",
  length(ref_idx), length(test_idx), length(unique(md$Sample_Origin[is_malig])),
  length(ali$hit_genes), length(lincs$genes),
  nrow(both), rho_full, rho_top50, rho_top50k, length(hit10),
  if (rho_top50 >= 0.5) "**✅ PASS**" else "❌ FAIL",
  paste(sprintf("- %s: rank %d", r1_df_kim$compound[r1_df_kim$compound %in% egfr_tkis], tki_ranks_kim), collapse="\n"),
  length(up_hit), length(c8_up), length(dn_hit), length(c8_dn),
  mean(c8_score, na.rm=TRUE),
  OUT
)
writeLines(summary_md, file.path(OUT, "summary.md"))
message("\n", summary_md)
