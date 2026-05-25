# experiments/baseline_maynard_tme/rerun_stageBC.R
#
# Fast-path: skip Stage A (load cached connectivity matrix + first-line ranks)
# and rerun Stage B+C only, to validate the T1.1 fix in mark_sensitive().
#
# Verifies: with global cutoff, different p1 should produce different
# n_residual and residual_top_state.

setwd("/Volumes/Leo/0522虚拟细胞")
source("R/persist/io.R")
source("R/persist/core.R")
source("R/persist/residual.R")

OUT <- "experiments/baseline_maynard_tme/outputs"

# Reload cohort + expr (cheap) ------------------------------------------------
message("[1/4] Reloading Maynard IM06 + LINCS ...")
m <- load_maynard_all()
lincs <- load_lincs_tcs()

md <- m$meta
md$cluster <- as.character(md$seurat_clusters)
ref_types <- c("alveolar type 2 cell", "alveolar type 1 cell", "club cell",
               "ciliated cell", "basal cell")
ref_mask <- md$Final_annotation %in% ref_types
ref_idx <- which(ref_mask)
test_mask <- md$Final_annotation == "tumor" & md$driver_gene == "EGFR"
test_idx <- which(test_mask)

state <- rep("other", nrow(md))
state[ref_idx] <- "ref"
state[test_idx] <- paste0("c", md$cluster[test_idx])

keep_cells <- which(state %in% c("ref", paste0("c", unique(md$cluster[test_idx]))))
expr <- m$data[, keep_cells]
state_keep <- state[keep_cells]

ali <- intersect_to_l1000(expr, lincs$genes)
expr_l1000 <- ali$expr
keep_genes <- !apply(expr_l1000, 1, function(v) all(is.na(v)))
expr_l1000 <- expr_l1000[keep_genes, , drop = FALSE]

# Disease signatures (cheap; gives ref_mean) ----------------------------------
ref_keep_mask <- state_keep == "ref"
ds <- compute_disease_signatures(expr_l1000, state_keep, ref_cells = ref_keep_mask)

# EGFR subset
egfr_in_keep <- which(state_keep != "ref")
expr_egfr <- expr_l1000[, egfr_in_keep, drop = FALSE]
state_egfr <- state_keep[egfr_in_keep]

# Load cached connectivity ----------------------------------------------------
message("[2/4] Loading cached connectivity matrix ...")
conn <- readRDS(file.path(OUT, "connectivity_matrix.rds"))
message(sprintf("  conn: %d x %d", nrow(conn), ncol(conn)))
stopifnot(nrow(conn) == length(state_egfr))

# Recover first_line_ranks (to get r_patient) ---------------------------------
r1_df <- read.table(file.path(OUT, "first_line_ranks.tsv"), sep="\t", header=TRUE,
                    stringsAsFactors = FALSE)
r1 <- setNames(r1_df$reversal_score, r1_df$compound)

# Same p1 candidate set as v2 -------------------------------------------------
M1 <- 20
egfr_tkis <- c("gefitinib","afatinib","erlotinib","trametinib","cobimetinib")
egfr_tki_in_l1000 <- intersect(egfr_tkis, r1_df$compound)
top_algo <- head(setdiff(r1_df$compound, egfr_tki_in_l1000), M1 - length(egfr_tki_in_l1000))
top_p1 <- c(egfr_tki_in_l1000, top_algo)
message(sprintf("[3/4] p1 candidates (n=%d): %s", length(top_p1), paste(top_p1, collapse=", ")))

# Rerun stage B+C with NEW global-cutoff mark_sensitive -----------------------
message("[4/4] Re-running score_combinations with global cutoff ...")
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

combos_egfr_p1 <- combos[combos$p1 %in% egfr_tki_in_l1000, ]
top_egfr_combos <- head(combos_egfr_p1[order(-combos_egfr_p1$score), ], 20)
write.table(top_egfr_combos, file.path(OUT, "combinations_egfr_tki_top20.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

# ----- Validation diagnostic ------------------------------------------------
message("\n=== T1.1 FIX VALIDATION ===")
# n_residual and residual_top_state per p1 (skip rows or representative rows)
per_p1 <- aggregate(cbind(n_residual) ~ p1 + residual_top_state, data=combos,
                    FUN = function(x) x[1])
per_p1 <- per_p1[order(per_p1$n_residual), ]
message("\nResidual size + top state per p1 (sorted by n_residual):")
print(per_p1)

message(sprintf("\nUnique n_residual values across p1: %d (was 1 pre-fix)",
                length(unique(per_p1$n_residual))))
message(sprintf("Unique residual_top_state values: %d (was 1 pre-fix)",
                length(unique(per_p1$residual_top_state))))

message("\n=== Top 10 overall combinations ===")
print(top30[1:10, c("p1","p2","r_patient_p1","r_residual_p2","redundancy","n_residual","residual_top_state","score")])

message("\n=== Top 10 EGFR-TKI-anchored ===")
print(head(top_egfr_combos, 10)[, c("p1","p2","r_patient_p1","r_residual_p2","redundancy","n_residual","residual_top_state","score")])

message("\n[done]")
