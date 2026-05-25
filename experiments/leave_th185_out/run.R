# experiments/leave_th185_out/run.R
#
# Task #18 — Reviewer Round-2 follow-up.
# Re-run Stage A + Stage B/C on Maynard EGFR-mut tumor cohort WITHOUT patient TH185.
# c8 cluster is 99.3% TH185 (951 / 958 c8 cells from TH185); after removal,
# 1144 EGFR-mut tumor cells remain (15 patients).
#
# Tests:
#   (a) Top-15 first-line ranking shift (rank correlation with full-cohort)
#   (b) Top EGFR-TKI-anchored combination still afatinib + A-443654?
#   (c) Mechanism-dependent residual still observed?

setwd("/Volumes/Leo/0522虚拟细胞")
source("R/persist/io.R")
source("R/persist/core.R")
source("R/persist/residual.R")

OUT <- "experiments/leave_th185_out/outputs"
BASE <- "experiments/baseline_maynard_tme/outputs"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ----- 1. Reload cohort + cached conn -----------------------------------------
message("[1/5] Loading Maynard IM06 + cached connectivity ...")
m <- load_maynard_all()
lincs <- load_lincs_tcs()
md <- m$meta
md$cluster <- as.character(md$seurat_clusters)

ref_types <- c("alveolar type 2 cell","alveolar type 1 cell","club cell",
               "ciliated cell","basal cell")
ref_idx  <- which(md$Final_annotation %in% ref_types)
test_mask <- md$Final_annotation == "tumor" & md$driver_gene == "EGFR"
test_idx <- which(test_mask)

# Per-cell patient IDs for the EGFR test cells
egfr_pt <- md$patient_id[test_idx]
cat("Original EGFR-mut tumor cells:", length(test_idx),
    "| TH185:", sum(egfr_pt == "TH185"),
    "| non-TH185:", sum(egfr_pt != "TH185"), "\n")

# Keep cells: ref + non-TH185 EGFR-mut tumor
keep_test_local <- which(egfr_pt != "TH185")  # local idx among test_idx
test_idx_lo185 <- test_idx[keep_test_local]
n_egfr_lo185 <- length(test_idx_lo185)
message(sprintf("  EGFR-mut tumor without TH185: %d cells (across %d patients)",
                n_egfr_lo185, length(unique(md$patient_id[test_idx_lo185]))))

# Build state for keep_cells; keep clusters as-is so c8 cluster will simply be empty
state <- rep("other", nrow(md))
state[ref_idx] <- "ref"
state[test_idx_lo185] <- paste0("c", md$cluster[test_idx_lo185])
keep_cells <- which(state %in% c("ref", paste0("c", unique(md$cluster[test_idx_lo185]))))

expr <- m$data[, keep_cells]
state_keep <- state[keep_cells]
ali <- intersect_to_l1000(expr, lincs$genes)
expr_l1000 <- ali$expr
keep_genes <- !apply(expr_l1000, 1, function(v) all(is.na(v)))
expr_l1000 <- expr_l1000[keep_genes, , drop = FALSE]

# EGFR subset (post-keep)
egfr_in_keep <- which(state_keep != "ref")
expr_egfr <- expr_l1000[, egfr_in_keep, drop = FALSE]
state_egfr <- state_keep[egfr_in_keep]
message(sprintf("  expr_egfr (lo-TH185): %d genes x %d cells", nrow(expr_egfr), ncol(expr_egfr)))
message(sprintf("  Cluster distribution (lo-TH185): %s",
                paste(names(table(state_egfr)), table(state_egfr), sep="=", collapse=", ")))

# ----- 2. Disease signatures + connectivity (re-derive on subset) -----------
message("[2/5] Re-deriving disease signatures + connectivity for lo-TH185 subset ...")
ref_keep_mask <- state_keep == "ref"
ds <- compute_disease_signatures(expr_l1000, state_keep, ref_cells = ref_keep_mask)
message(sprintf("  states with sigs: %d", nrow(ds$D)))

# Reuse cached conn but subset rows to non-TH185 cells (saves 20 min)
conn_full <- readRDS(file.path(BASE, "connectivity_matrix.rds"))  # 2102 x 1679 — full EGFR cohort

# Build mapping: which rows of conn_full correspond to non-TH185 cells?
# conn_full rows are the EGFR-mut tumor cells in the order they appeared in expr_egfr
# from v2 baseline (i.e., test_idx order). We need the indices among test_idx that are non-TH185.
keep_in_conn <- which(egfr_pt != "TH185")  # indices into test_idx, same as keep_test_local
conn <- conn_full[keep_in_conn, ]
stopifnot(nrow(conn) == ncol(expr_egfr))
message(sprintf("  conn (subset): %d cells x %d compounds", nrow(conn), ncol(conn)))

# ----- 3. State reversal + first-line ranking -------------------------------
message("[3/5] State reversal + first-line ranking ...")
state_rev <- compute_state_reversal(ds$D, lincs$tcs)
state_egfr_valid <- state_egfr[state_egfr %in% rownames(state_rev)]
state_w <- prop.table(table(state_egfr_valid))
state_w_named <- as.numeric(state_w)
names(state_w_named) <- names(state_w)
r1_lo185 <- rank_first_line(state_rev, state_w_named)
r1_lo185_df <- data.frame(compound = names(r1_lo185),
                          reversal_score = unname(r1_lo185))
r1_lo185_df <- r1_lo185_df[order(-r1_lo185_df$reversal_score), ]
write.table(r1_lo185_df, file.path(OUT, "first_line_ranks_lo185.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

# Compare to full-cohort ranking
r1_full_df <- read.table(file.path(BASE, "first_line_ranks.tsv"), sep="\t",
                         header=TRUE, stringsAsFactors=FALSE)
both <- merge(
  data.frame(compound = r1_full_df$compound, rank_full = seq_len(nrow(r1_full_df))),
  data.frame(compound = r1_lo185_df$compound, rank_lo185 = seq_len(nrow(r1_lo185_df))),
  by = "compound"
)
both <- both[order(both$rank_full), ]
top20_full <- head(both, 20)
top20_full$delta_rank <- top20_full$rank_lo185 - top20_full$rank_full

cat("\n=== Top-20 first-line (full cohort) — rank shift after dropping TH185 ===\n")
print(top20_full)

rho <- cor(both$rank_full, both$rank_lo185, method="spearman")
rho_top50 <- cor(both$rank_full[both$rank_full <= 50],
                 both$rank_lo185[both$rank_full <= 50], method="spearman")
message(sprintf("\nSpearman ρ first-line ranks full vs lo-TH185: ρ=%.3f (all), ρ=%.3f (top-50)",
                rho, rho_top50))

# EGFR TKI rank check
egfr_tkis <- c("gefitinib","afatinib","erlotinib","trametinib","cobimetinib")
message("\nEGFR TKI ranks: full vs lo-TH185")
egfr_tki_ranks <- both[both$compound %in% egfr_tkis, ]
print(egfr_tki_ranks)

# ----- 4. Stage B + C with same p1 list ----------------------------------
message("\n[4/5] Stage B + C ...")
M1 <- 20
egfr_tki_in_l1000 <- intersect(egfr_tkis, r1_lo185_df$compound)
top_algo <- head(setdiff(r1_lo185_df$compound, egfr_tki_in_l1000),
                 M1 - length(egfr_tki_in_l1000))
top_p1_lo185 <- c(egfr_tki_in_l1000, top_algo)

combos <- score_combinations(
  expr_l1000 = expr_egfr,
  conn = conn,
  state = state_egfr,
  ref_mean = ds$ref_mean,
  tcs = lincs$tcs,
  p1_list = top_p1_lo185,
  r_patient = r1_lo185,
  alpha = 1, beta = 1, gamma = 0.5,
  tau_q = 0.25, n_min = 100, theta_redund = 0.30
)
write.table(combos, file.path(OUT, "combinations_full_lo185.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

top30 <- head(combos, 30)
top_egfr <- head(combos[combos$p1 %in% egfr_tki_in_l1000, ], 30)
write.table(top_egfr, file.path(OUT, "combinations_egfr_top_lo185.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

cat("\n=== Top 10 OVERALL combinations (lo-TH185) ===\n")
print(top30[1:10, c("p1","p2","r_patient_p1","r_residual_p2","redundancy",
                    "n_residual","residual_top_state","score")])
cat("\n=== Top 10 EGFR-TKI-anchored (lo-TH185) ===\n")
print(head(top_egfr, 10)[, c("p1","p2","r_patient_p1","r_residual_p2","redundancy",
                              "n_residual","residual_top_state","score")])

# Specifically check afatinib + A-443654 rank
af_a443 <- combos[combos$p1 == "afatinib" & combos$p2 == "A-443654", ]
af_a443_rank_lo185 <- which(combos$p1 == "afatinib" & combos$p2 == "A-443654")
af_a443_anchor_rank <- which(top_egfr$p1 == "afatinib" & top_egfr$p2 == "A-443654")
message(sprintf("\nafatinib + A-443654: lo-TH185 score=%.4f, overall rank=%d, EGFR-anchored rank=%d",
                if (nrow(af_a443) > 0) af_a443$score[1] else NA,
                if (length(af_a443_rank_lo185) > 0) af_a443_rank_lo185[1] else NA,
                if (length(af_a443_anchor_rank) > 0) af_a443_anchor_rank[1] else NA))

# ----- 5. Summary -----------------------------------------------------------
message("\n[5/5] Writing summary ...")
summary_md <- sprintf("# Task #18 — Leave-TH185-Out Stage A Sensitivity

## Setup
Reviewer Round-2 concern: c8 cluster is 99.3%% from patient TH185 (951/958 c8 cells).
This re-runs Stage A + Stage B/C on the Maynard EGFR-mut cohort with TH185
**excluded**. If the framework's top predictions hold in the remaining 15 patients
× 1,144 cells, the conclusion is single-patient-robust.

## Cohort

- EGFR-mut tumor cells dropped: 958 (TH185)
- EGFR-mut tumor cells kept: %d (across %d patients)
- Reference cells (non-malignant lung epi) kept: %d (unchanged)
- Connectivity matrix reused from full cohort (row-subset), saving 20 min

## Stage A — First-line ranking stability

- **Spearman ρ all compounds (full vs lo-TH185)**: %.3f
- **Spearman ρ top-50 (full vs lo-TH185)**: %.3f

### EGFR TKI ranks (full → lo-TH185)
%s

## Stage B + C — Top EGFR-TKI-anchored combination

- afatinib + A-443654 (the published EGFR-TKI + IGF-AKT-bypass pair):
  - lo-TH185 score: %s
  - lo-TH185 overall rank: %s
  - lo-TH185 EGFR-anchored rank: %s

If still in top 5 EGFR-anchored, the prediction is single-patient-robust.

## Top 5 EGFR-anchored (lo-TH185)
%s

## Interpretation
- Top-50 Spearman ρ %s indicates pipeline ranking is %s robust to TH185 removal.
- afatinib + A-443654 EGFR-anchored rank %s after removal → the combination
  prediction is %s primarily a function of TH185's expression profile.

## Files
- `first_line_ranks_lo185.tsv`
- `combinations_full_lo185.tsv`
- `combinations_egfr_top_lo185.tsv`
",
n_egfr_lo185, length(unique(md$patient_id[test_idx_lo185])),
length(ref_idx),
rho, rho_top50,
paste(capture.output(print(egfr_tki_ranks, row.names=FALSE)), collapse="\n"),
if (nrow(af_a443) > 0) sprintf("%.4f", af_a443$score[1]) else "NA",
if (length(af_a443_rank_lo185) > 0) as.character(af_a443_rank_lo185[1]) else "NA",
if (length(af_a443_anchor_rank) > 0) as.character(af_a443_anchor_rank[1]) else "NA",
paste(capture.output(print(head(top_egfr, 5)[, c("p1","p2","score","n_residual","residual_top_state")],
                            row.names=FALSE)), collapse="\n"),
sprintf("%.3f", rho_top50),
ifelse(rho_top50 > 0.7, "strongly", ifelse(rho_top50 > 0.5, "moderately", "weakly")),
if (length(af_a443_anchor_rank) > 0) as.character(af_a443_anchor_rank[1]) else "NA",
ifelse(length(af_a443_anchor_rank) > 0 && af_a443_anchor_rank[1] <= 5,
       "**not**", "potentially"))

writeLines(summary_md, file.path(OUT, "summary.md"))
message("\n", summary_md)
