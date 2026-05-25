# experiments/cross_cohort_lambrechts/run.R — S4 cross-cohort on Lambrechts 2018
#
# Lambrechts log2cpm uses Ensembl gene IDs; we map to HGNC via featuredata,
# then intersect with L1000 landmark genes (HGNC).
#
# Strategy:
#   reference: Alveolar (1,710) + Epi (214) = 1,924 non-malignant lung epi
#   test: tumor (7,447) — Lambrechts is treatment-naive LUAD + LUSC
#   compute first-line ranking → Spearman vs Maynard

setwd("/Volumes/Leo/0522虚拟细胞")
source("R/persist/io.R")
source("R/persist/core.R")

OUT <- "experiments/cross_cohort_lambrechts/outputs"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ----- Load Lambrechts AllSamples -------------------------------------------
message("[1/6] Loading Lambrechts AllSamples (~9 GB decompressed) ...")
t0 <- Sys.time()
env <- new.env()
load("/tmp/lamb_all.rds", envir = env)
ld <- env$log2cpm
fd <- env$featuredata
ts <- env$tsne.data
message(sprintf("  loaded in %.1f s — log2cpm: %dx%d, dbCluster freqs:",
                as.numeric(Sys.time()-t0, units="secs"),
                nrow(ld), ncol(ld)))
print(table(ts$dbCluster))

# ----- LINCS L1000 + Maynard ranks ------------------------------------------
message("[2/6] Loading LINCS TCS + Maynard ranks (comparison anchor) ...")
lincs <- load_lincs_tcs()
maynard_r1 <- read.delim("experiments/baseline_maynard_tme/outputs/first_line_ranks.tsv",
                        stringsAsFactors = FALSE)

# ----- Map Ensembl → HGNC + restrict to L1000 -------------------------------
message("[3/6] Mapping Ensembl → HGNC + intersecting with L1000 ...")
ensembl_to_hgnc <- setNames(as.character(fd$Associated.Gene.Name), rownames(fd))
ld_hgnc <- rownames(ld)
ld_hgnc <- ensembl_to_hgnc[ld_hgnc]
# Some Ensembl IDs not in featuredata index — fall back to NA
na_idx <- is.na(ld_hgnc)
message(sprintf("  log2cpm rows mapped to HGNC: %d / %d (NA: %d)",
                sum(!na_idx), length(ld_hgnc), sum(na_idx)))

# Use HGNC names; collapse duplicate HGNC by mean
keep <- !na_idx & !duplicated(ld_hgnc)
ld_kept <- as.matrix(ld[keep, , drop = FALSE])
rownames(ld_kept) <- ld_hgnc[keep]

# Restrict to L1000 landmarks
ali <- intersect_to_l1000(ld_kept, lincs$genes)
expr_l1000 <- ali$expr
keep_genes <- !apply(expr_l1000, 1, function(v) all(is.na(v)))
expr_l1000 <- expr_l1000[keep_genes, , drop = FALSE]
message(sprintf("  expr_l1000: %d L1000 genes × %d cells", nrow(expr_l1000), ncol(expr_l1000)))

# ----- Define ref + test -----------------------------------------------------
message("[4/6] Defining reference (Alveolar+Epi) + test (tumor) ...")
ref_cells <- ts$dbCluster %in% c("Alveolar", "Epi")
test_cells <- ts$dbCluster == "tumor"
message(sprintf("  reference (Alveolar+Epi): %d", sum(ref_cells)))
message(sprintf("  test (tumor):              %d", sum(test_cells)))

state <- rep("other", ncol(expr_l1000))
state[ref_cells] <- "ref"
# Tumor cells get their dbCluster sub-label if any; else assign to "tumor_all"
state[test_cells] <- "tumor_all"  # no patient/cluster split available
table(state)

keep_cells <- state != "other"
expr_l1000 <- expr_l1000[, keep_cells]
state <- state[keep_cells]

# Free big objects
rm(env, ld, ld_kept); gc()

# ----- Stage A.1 disease signatures ------------------------------------------
message("[5/6] Stage A.1 — disease signatures (tumor vs non-malig epi) ...")
ds <- compute_disease_signatures(expr_l1000, state, ref_cells = (state == "ref"))
message(sprintf("  states with signatures: %d", nrow(ds$D)))
print(ds$state_sizes)

# ----- Stage A.3/A.4 — first-line ranking -----------------------------------
message("[6/6] Stage A.3+A.4 — state reversal + first-line ranking ...")
state_rev <- compute_state_reversal(ds$D, lincs$tcs)
# Only one tumor state ("tumor_all"); weight = 1
r1_lamb <- as.numeric(state_rev["tumor_all", ])
names(r1_lamb) <- colnames(state_rev)
r1_df_lamb <- data.frame(compound = names(r1_lamb), reversal_score = unname(r1_lamb))
r1_df_lamb <- r1_df_lamb[order(-r1_df_lamb$reversal_score), ]
write.table(r1_df_lamb, file.path(OUT, "first_line_ranks_lambrechts.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

# ----- S4 acceptance: Spearman ρ Maynard ↔ Lambrechts ------------------------
message("\n=== S4 Acceptance: Spearman ρ across cohorts ===")
both <- merge(maynard_r1, r1_df_lamb, by = "compound", suffixes = c("_maynard","_lamb"))
message(sprintf("  Common compounds: %d", nrow(both)))

rho_full <- cor(both$reversal_score_maynard, both$reversal_score_lamb,
                method="spearman", use="complete.obs")
maynard_top50 <- head(maynard_r1$compound, 50)
both50 <- both[both$compound %in% maynard_top50, ]
rho_top50 <- cor(both50$reversal_score_maynard, both50$reversal_score_lamb,
                 method="spearman", use="complete.obs")
maynard_top100 <- head(maynard_r1$compound, 100)
both100 <- both[both$compound %in% maynard_top100, ]
rho_top100 <- cor(both100$reversal_score_maynard, both100$reversal_score_lamb,
                  method="spearman", use="complete.obs")

message(sprintf("  ρ all (%d compounds):       %.3f", nrow(both), rho_full))
message(sprintf("  ρ Maynard top-50 (%d):       %.3f", nrow(both50), rho_top50))
message(sprintf("  ρ Maynard top-100 (%d):      %.3f", nrow(both100), rho_top100))

# EGFR TKI ranks in Lambrechts (sanity)
egfr_tkis <- c("gefitinib","afatinib","erlotinib","trametinib","cobimetinib")
message("\nEGFR TKI ranks in Lambrechts (total ", nrow(r1_df_lamb), " compounds):")
print(r1_df_lamb[r1_df_lamb$compound %in% egfr_tkis, ])

# Top-15 overlap with Maynard
message("\nMaynard top-10 first-line and their Lambrechts ranks:")
m_top10 <- head(maynard_r1$compound, 10)
lamb_rank_idx <- match(m_top10, r1_df_lamb$compound)
result <- data.frame(maynard_top = m_top10,
                     maynard_score = head(maynard_r1$reversal_score, 10),
                     lamb_rank = lamb_rank_idx,
                     lamb_score = r1_df_lamb$reversal_score[lamb_rank_idx])
print(result)

write.table(both, file.path(OUT, "ranks_comparison.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

# ----- Summary ---------------------------------------------------------------
summary_md <- sprintf(
"# Cross-cohort validation — Lambrechts 2018 (S4)

## Cohort
- Reference: %d non-malignant lung epithelial (Alveolar + Epi from Lambrechts)
- Test: %d tumor cells (treatment-naive LUAD + LUSC)
- L1000 overlap (Ensembl→HGNC mapped): %d / %d landmark genes

## S4 acceptance — Spearman ρ Maynard ↔ Lambrechts first-line ranks
| Scope | Compounds | Spearman ρ |
|---|---|---|
| All compounds | %d | **%.3f** |
| Maynard top-50 | %d | **%.3f** |
| Maynard top-100 | %d | **%.3f** |

Threshold S4: ρ ≥ 0.5 on top-50 → %s

## EGFR TKI ranks in Lambrechts
%s

Outputs: `%s/`",
  sum(ref_cells), sum(test_cells),
  length(ali$hit_genes), length(lincs$genes),
  nrow(both), rho_full, nrow(both50), rho_top50, nrow(both100), rho_top100,
  if (rho_top50 >= 0.5) "**✅ PASS**" else "❌ FAIL",
  paste(sprintf("- %s: rank %d in Lambrechts",
                r1_df_lamb$compound[r1_df_lamb$compound %in% egfr_tkis],
                match(r1_df_lamb$compound[r1_df_lamb$compound %in% egfr_tkis], r1_df_lamb$compound)),
        collapse="\n"),
  OUT
)
writeLines(summary_md, file.path(OUT, "summary.md"))
message("\n", summary_md)
