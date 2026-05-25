# experiments/baseline_maynard/run_baseline.R — End-to-end Stage A+B+C on Maynard 2020
#
# This is the S1 acceptance test:
#   - load Maynard NI04 tumor cells
#   - restrict to EGFR-mut subset (project scope)
#   - compute disease signatures per Seurat cluster (state proxy)
#   - compute cell × compound connectivity (Spearman vs LINCS TCS)
#   - rank first-line drugs
#   - run Stage B+C: for each of top-M1 p1, find residual + second drug
#   - save artifacts under experiments/baseline_maynard/outputs/

setwd("/Volumes/Leo/0522虚拟细胞")
source("R/persist/io.R")
source("R/persist/core.R")
source("R/persist/residual.R")

OUT <- "experiments/baseline_maynard/outputs"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ----- Load data -------------------------------------------------------------
message("[1/6] Loading Maynard NI04 tumor object ...")
maynard <- load_maynard_tumor()
message(sprintf("  cells=%d  genes=%d", maynard$n_cells, maynard$n_genes))

message("[2/6] Loading LINCS L1000 TCS bundle ...")
lincs <- load_lincs_tcs()
message(sprintf("  compounds=%d  landmark genes=%d",
                lincs$n_compounds, lincs$n_genes))

# ----- Restrict to EGFR-mut + reasonable reference --------------------------
md <- maynard$meta
md$cluster <- as.character(md$seurat_clusters)
egfr_cells <- which(md$driver_gene == "EGFR")
non_egfr <- which(md$driver_gene != "EGFR" | is.na(md$driver_gene))
message(sprintf("[3/6] EGFR-mut tumor cells: %d  | non-EGFR (ref pool): %d",
                length(egfr_cells), length(non_egfr)))

# State labels: only EGFR cells get a real state; non-EGFR are reference pool
state <- rep("ref", ncol(maynard$data))
state[egfr_cells] <- paste0("c", md$cluster[egfr_cells])
ref_mask <- state == "ref"

# Subset to genes overlapping L1000 landmarks
ali <- intersect_to_l1000(maynard$data, lincs$genes)
expr_l1000 <- ali$expr
hit_genes <- ali$hit_genes

# Drop NA-row genes for downstream math
keep <- !apply(expr_l1000, 1, function(v) all(is.na(v)))
expr_l1000 <- expr_l1000[keep, , drop = FALSE]
message(sprintf("  expr_l1000 dims: %d genes x %d cells", nrow(expr_l1000), ncol(expr_l1000)))

# ----- Stage A.1: disease signatures ----------------------------------------
message("[4/6] Stage A.1 — disease signatures per Seurat cluster ...")
ds <- compute_disease_signatures(expr_l1000, state, ref_cells = ref_mask)
message(sprintf("  states with signatures: %d", nrow(ds$D)))
state_sizes <- as.integer(table(state[egfr_cells]))
names(state_sizes) <- names(table(state[egfr_cells]))
print(state_sizes)
write.table(ds$D,
            file = file.path(OUT, "disease_signatures.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)

# ----- Stage A.2: cell × compound connectivity (EGFR cells only) -------------
message("[5/6] Stage A.2 — cell × compound Spearman connectivity ...")
expr_egfr <- expr_l1000[, egfr_cells, drop = FALSE]
state_egfr <- state[egfr_cells]
conn <- compute_connectivity(expr_egfr, lincs$tcs, chunk = 100)
message(sprintf("  connectivity dim: %d cells x %d compounds",
                nrow(conn), ncol(conn)))
saveRDS(conn, file.path(OUT, "connectivity_matrix.rds"))

# ----- Stage A.3 + A.4: state reversal + first-line ranking ------------------
message("[6/6] Stage A.3+A.4 — state reversal + patient-level rank ...")
state_rev <- compute_state_reversal(ds$D, lincs$tcs)
write.table(state_rev,
            file = file.path(OUT, "state_reversal.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)

# weights = EGFR-cluster proportions
egfr_state_only <- state_egfr[state_egfr %in% rownames(state_rev)]
state_w <- prop.table(table(egfr_state_only))
state_w_named <- as.numeric(state_w)
names(state_w_named) <- names(state_w)
r1 <- rank_first_line(state_rev, state_w_named)
r1_df <- data.frame(compound = names(r1), reversal_score = unname(r1))
r1_df <- r1_df[order(-r1_df$reversal_score), ]
write.table(r1_df, file = file.path(OUT, "first_line_ranks.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
message("  Top 10 first-line candidates:")
print(head(r1_df, 10))

# ----- Stage B + C: residual-driven combinations -----------------------------
M1 <- 20
top_p1 <- head(r1_df$compound, M1)
message(sprintf("\nStage B+C — top %d p1 → residual + second drug scoring ...", M1))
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
write.table(combos, file = file.path(OUT, "combinations_full.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
top30 <- head(combos, 30)
write.table(top30, file = file.path(OUT, "combinations_top30.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
message("\nTop 10 combinations (Stage A+B+C):")
print(top30[1:10, c("p1","p2","r_patient_p1","r_residual_p2","redundancy","n_residual","residual_top_state","score")])

# ----- Provenance summary ----------------------------------------------------
summary_md <- sprintf(
  "# PERSIST baseline on Maynard 2020 (EGFR-mut subset)\n
- Cohort: %d EGFR-mut tumor cells (%d patients) vs %d non-EGFR reference cells
- L1000 landmark gene overlap: %d / %d
- States: %s (sizes: %s)
- Stage A: top first-line candidate = **%s** (score %.4f)
- Stage B+C: %d combinations scored; top = **%s + %s** (composite %.4f, residual=%d cells)\n
Output files under `%s/`.\n",
  length(egfr_cells),
  length(unique(md$patient_id[egfr_cells])),
  length(non_egfr),
  length(hit_genes), length(lincs$genes),
  paste(names(state_sizes), collapse=", "),
  paste(state_sizes, collapse=", "),
  r1_df$compound[1], r1_df$reversal_score[1],
  nrow(combos),
  top30$p1[1], top30$p2[1], top30$score[1], top30$n_residual[1],
  OUT
)
writeLines(summary_md, file.path(OUT, "summary.md"))
message("\n", summary_md)
message("\nAll outputs saved to: ", OUT)
