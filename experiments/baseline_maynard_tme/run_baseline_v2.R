# experiments/baseline_maynard_tme/run_baseline_v2.R — Refined baseline with TME reference
#
# Improvements over v1:
#   - Reference = non-malignant lung epithelial cells (AT2/AT1/club/ciliated/basal)
#     instead of "non-EGFR tumor cells" — gives clean "tumor vs normal lung" signature
#   - Loads IM06 (all 23,261 cells) instead of NI04 (3,754 tumor-only)
#   - Reports rank of FDA-approved EGFR TKIs as sanity check
#
# Targets S1.a (pipeline) + better biology than v1.

setwd("/Volumes/Leo/0522虚拟细胞")
source("R/persist/io.R")
source("R/persist/core.R")
source("R/persist/residual.R")

OUT <- "experiments/baseline_maynard_tme/outputs"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ----- Load IM06 ------------------------------------------------------------
message("[1/7] Loading Maynard IM06 (all 23,261 cells, ~6.7 GB) ...")
m <- load_maynard_all()
message(sprintf("  cells=%d  genes=%d", m$n_cells, m$n_genes))

# ----- LINCS L1000 ---------------------------------------------------------
message("[2/7] Loading LINCS L1000 TCS bundle ...")
lincs <- load_lincs_tcs()
message(sprintf("  compounds=%d  landmark genes=%d", lincs$n_compounds, lincs$n_genes))

# ----- Define reference + test cohorts -------------------------------------
md <- m$meta
md$cluster <- as.character(md$seurat_clusters)

# Non-malignant lung epithelial — clean reference
ref_types <- c("alveolar type 2 cell", "alveolar type 1 cell", "club cell",
               "ciliated cell", "basal cell")
ref_mask <- md$Final_annotation %in% ref_types
ref_idx <- which(ref_mask)

# EGFR-mut tumor cells — the project subset
test_mask <- md$Final_annotation == "tumor" & md$driver_gene == "EGFR"
test_idx <- which(test_mask)

message(sprintf("[3/7] Reference (non-malignant lung epi): %d cells (%s)",
                length(ref_idx),
                paste(table(md$Final_annotation[ref_idx]), collapse=", ")))
message(sprintf("       Test (EGFR-mut tumor): %d cells", length(test_idx)))

# Build per-cell state label: EGFR tumor cells get cluster as state, ref cells get "ref"
state <- rep("other", nrow(md))
state[ref_idx] <- "ref"
state[test_idx] <- paste0("c", md$cluster[test_idx])

# Restrict expression to ref + test cells (drop "other" to save memory)
keep_cells <- which(state %in% c("ref", paste0("c", unique(md$cluster[test_idx]))))
expr <- m$data[, keep_cells]
state_keep <- state[keep_cells]
md_keep <- md[keep_cells, ]
message(sprintf("       Working set: %d cells (ref + EGFR test only)", length(keep_cells)))

# Subset to L1000 landmark genes
ali <- intersect_to_l1000(expr, lincs$genes)
expr_l1000 <- ali$expr
keep_genes <- !apply(expr_l1000, 1, function(v) all(is.na(v)))
expr_l1000 <- expr_l1000[keep_genes, , drop = FALSE]
message(sprintf("       expr_l1000: %d L1000 genes x %d cells",
                nrow(expr_l1000), ncol(expr_l1000)))

# ----- Stage A.1: disease signatures with TME reference --------------------
message("[4/7] Stage A.1 — disease signatures (vs non-malignant lung epi) ...")
ref_keep_mask <- state_keep == "ref"
ds <- compute_disease_signatures(expr_l1000, state_keep, ref_cells = ref_keep_mask)
message(sprintf("  states with signatures: %d", nrow(ds$D)))
print(ds$state_sizes)
write.table(ds$D, file.path(OUT, "disease_signatures.tsv"),
            sep="\t", quote=FALSE, col.names=NA)

# Show top up/down genes for largest state — sanity check
largest_state <- names(sort(table(state_keep[state_keep != "ref"]), decreasing=TRUE))[1]
sig <- sort(ds$D[largest_state, ], decreasing=TRUE)
sig <- sig[!is.na(sig)]
message(sprintf("\nSig of largest EGFR cluster (%s) — sanity check:", largest_state))
message("  Top 10 UP genes:")
print(head(sig, 10))
message("  Top 10 DOWN genes:")
print(tail(sig, 10))

# ----- Stage A.2: connectivity for EGFR cells -------------------------------
message("\n[5/7] Stage A.2 — cell × compound connectivity ...")
egfr_in_keep <- which(state_keep != "ref")
expr_egfr <- expr_l1000[, egfr_in_keep, drop = FALSE]
state_egfr <- state_keep[egfr_in_keep]
conn <- compute_connectivity(expr_egfr, lincs$tcs, chunk = 100)
message(sprintf("  connectivity dim: %d cells x %d compounds",
                nrow(conn), ncol(conn)))
saveRDS(conn, file.path(OUT, "connectivity_matrix.rds"))

# ----- Stage A.3 + A.4: state reversal + ranking ----------------------------
message("[6/7] Stage A.3+A.4 — state reversal + first-line ranking ...")
state_rev <- compute_state_reversal(ds$D, lincs$tcs)
write.table(state_rev, file.path(OUT, "state_reversal.tsv"),
            sep="\t", quote=FALSE, col.names=NA)

# state weights from EGFR cell distribution among valid states
state_egfr_valid <- state_egfr[state_egfr %in% rownames(state_rev)]
state_w <- prop.table(table(state_egfr_valid))
state_w_named <- as.numeric(state_w)
names(state_w_named) <- names(state_w)
r1 <- rank_first_line(state_rev, state_w_named)
r1_df <- data.frame(compound = names(r1), reversal_score = unname(r1))
r1_df <- r1_df[order(-r1_df$reversal_score), ]
write.table(r1_df, file.path(OUT, "first_line_ranks.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

# Sanity check: where do EGFR TKIs rank now?
egfr_tkis <- c("gefitinib","afatinib","erlotinib","trametinib","cobimetinib")
tki_ranks <- which(r1_df$compound %in% egfr_tkis)
message("\nEGFR pathway inhibitor first-line ranks (out of ", nrow(r1_df), " compounds):")
print(r1_df[r1_df$compound %in% egfr_tkis, ])
message("\nTop 15 first-line candidates:")
print(head(r1_df, 15))

# ----- Stage B + C: residual-driven combinations ----------------------------
message("\n[7/7] Stage B+C — top-M1 p1 → residual + second drug scoring ...")
M1 <- 20
# Prefer EGFR TKIs as p1 (clinical reality) + algorithm top picks
egfr_tki_in_l1000 <- intersect(egfr_tkis, r1_df$compound)
top_algo <- head(setdiff(r1_df$compound, egfr_tki_in_l1000), M1 - length(egfr_tki_in_l1000))
top_p1 <- c(egfr_tki_in_l1000, top_algo)
message(sprintf("  p1 candidates (forced EGFR TKIs + top algo): %s",
                paste(top_p1, collapse=", ")))

combos <- score_combinations(
  expr_l1000 = expr_egfr,
  conn = conn,
  state = state_egfr,
  ref_mean = ds$ref_mean,
  tcs = lincs$tcs,
  p1_list = top_p1,
  r_patient = r1,
  alpha = 1, beta = 1, gamma = 0.5,
  tau_q = 0.25, n_min = 100, theta_redund = 0.30
)
write.table(combos, file.path(OUT, "combinations_full.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)
top30 <- head(combos, 30)
write.table(top30, file.path(OUT, "combinations_top30.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

# Focus: combinations with EGFR TKI as p1
combos_egfr_p1 <- combos[combos$p1 %in% egfr_tki_in_l1000, ]
top_egfr_combos <- head(combos_egfr_p1[order(-combos_egfr_p1$score), ], 20)
write.table(top_egfr_combos, file.path(OUT, "combinations_egfr_tki_top20.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

message("\n=== Top 10 OVERALL combinations ===")
print(top30[1:10, c("p1","p2","r_patient_p1","r_residual_p2","redundancy","n_residual","residual_top_state","score")])

message("\n=== Top 10 combinations with EGFR TKI as first-line (clinical anchor) ===")
print(head(top_egfr_combos, 10)[, c("p1","p2","r_patient_p1","r_residual_p2","redundancy","n_residual","residual_top_state","score")])

# ----- Summary --------------------------------------------------------------
summary_md <- sprintf(
"# PERSIST baseline v2 — Maynard 2020 EGFR-mut with TME reference

- IM06 source: %d total cells, %d non-malignant lung epi reference (%s), %d EGFR-mut tumor test
- L1000 overlap: %d / %d landmark genes
- 15 cluster states (sizes: %s)
- EGFR TKI first-line ranks: %s
- Stage A top single-agent (any compound): **%s** (score %.4f)
- Stage B+C: %d combinations scored
  - Overall top: **%s + %s** (composite %.4f, residual=%d)
  - Best EGFR-TKI-anchored: **%s + %s** (composite %.4f, residual=%d)

Outputs: `%s/`",
  m$n_cells, length(ref_idx),
  paste(table(md$Final_annotation[ref_idx]), collapse=","),
  length(test_idx),
  length(ali$hit_genes), length(lincs$genes),
  paste(as.integer(table(state_egfr)), collapse=","),
  paste(sprintf("%s=%d", r1_df$compound[r1_df$compound %in% egfr_tkis],
                tki_ranks), collapse="; "),
  r1_df$compound[1], r1_df$reversal_score[1],
  nrow(combos),
  top30$p1[1], top30$p2[1], top30$score[1], top30$n_residual[1],
  if (nrow(top_egfr_combos) > 0) top_egfr_combos$p1[1] else "—",
  if (nrow(top_egfr_combos) > 0) top_egfr_combos$p2[1] else "—",
  if (nrow(top_egfr_combos) > 0) top_egfr_combos$score[1] else NA,
  if (nrow(top_egfr_combos) > 0) top_egfr_combos$n_residual[1] else NA,
  OUT
)
writeLines(summary_md, file.path(OUT, "summary.md"))
message("\n", summary_md)
